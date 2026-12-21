# A single integer from the products of ordinary signed sums

## A question about a multiplication table

Let $p$ have $m$ bits, let $`y\in\mathbb F_p^\times`$ have order at least $m$, and take

~~~math
          B=\sum_{i=0}^{m-1}\{0,y^i\},\qquad S=\ln|B|\le\rho m,
          \qquad D=(B-B)\setminus\{0\}.
~~~

Fix a sufficiently small absolute constant $\rho>0$. In the following question the variables are **ordinary integers**, even though we read the table in the prime field.

**Can we assign integers to the elements of $D$ so that**

~~~math
 \boxed{\begin{gathered}
   g(1)=0,\qquad 1\le g(y)\le C,
   \\ g(a)+g(b)=g(c)+g(d)
                 \quad\text{whenever }a,b,c,d\in D,\quad ab=cd\ ?
 \end{gathered}}                                                       \tag{1}
~~~

Require one absolute $C$ at every sufficiently large bit length, for all but a vanishing proportion of the primes there and every such $y$ at those primes. The other integer labels have no size restriction. This is equivalent to uniform exponential growth of ordinary binary sums.

There is a version at **every prime**. Use the same question on

~~~math
          U=\{a\in\mathbb F_p^\times: |B+aB|\le |B|^{3/2}\}
~~~

in place of $D$. Here too uniform boundedness in (1) is equivalent to exponential growth. Neither question requires a choice of exponent or of a second generator.

## The integer and the theorem

For $A=D$ or $U$ take the subgroup of $\mathbb Z$ of all possible $g(y)$, using just the homogeneous equations in (1) including $g(1)=0$. Write $I(A,y)$ for its nonnegative generator. Equivalently take a basis of the integer kernel of the matrix of the equations and the gcd of its $y$-coordinates. The convention is zero for the zero subgroup. The two sets contain $1,y$ for all sufficiently large inputs here. For $D$ this is immediate. For $U$ use the [fixed digit comparison (1)](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support) giving $`\ln|B+B|=S+O(\eta S)`$, and $`B+yB\subseteq B+B+\{0,y^m\}`$. Here $s=S/m$, $L=\ln(1/s)$ and $\eta=(\ln L)/L$, and $S\ge\ln m$ by the order assumption.

Let $`h_m`$ be the smallest positive log Mahler measure of an algebraic unit through degree $m$. At every sufficiently large bit length,

~~~math
 \boxed{\begin{aligned}
    1\le I(U,y)&\le (1+O(\eta))\,\frac{S}{m h_m}
                               &&\text{at every prime},
    \\ 1\le I(D,y)&\le (1+O(\eta))\,\frac{S}{m h_m}
                               &&\text{outside at most }
                                    e^{(100\rho+o(1))m}\text{ primes}.
 \end{aligned}}                                                        \tag{2}
~~~

In fact the two integers on the same input both divide a single positive integer satisfying this upper bound outside the exceptional primes. We get $O((\ln m/\ln\ln m)^3)$ unconditionally from the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md).

If uniform exponential growth fails, **every prescribed positive integer $b$ occurs simultaneously as both integers** at a positive fraction of the primes at each sufficiently large bit length depending on $b$. Thus even one fixed integer absent at arbitrarily large bit lengths, for either statistic and with the same allowances for exceptional primes, would prove exponential growth. The argument does not establish such an absence.

## Integer labels at every prime

Apply the [common field and short product identities (2)–(3)](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-finite-statistic-at-the-full-width) and the [ordinary comparison (2)–(3)](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set). We have a nontorsion unit $\beta$ lifting $y$, a field $F=\mathbb Q(\beta)$ of degree $d\le m$, and lifts $\ell(a)\in F^\times$ of all $a\in U$ which respect every product equality in (1). With $h$ denoting absolute logarithmic height,

~~~math
      K=S+O(\eta S),\qquad H=d h(\beta)=\ln M(\beta)\le K/m,
             \qquad d h(\ell(a))\le 2K .
~~~

Here $\ell(1)=1$ and $\ell(y)=\beta$. The latter follows from uniqueness by height at the common prime, or by applying the product formula directly to $\ell(y)-\beta$ if it is nonzero.

In the free abelian group of units modulo roots of unity write

~~~math
              \beta=\xi\theta^k,\qquad k\ge1,\quad \xi\in\mu(F),
~~~

with the class of $\theta$ primitive. Extend it to a basis and use the integer homomorphism taking its coordinate. This homomorphism extends from units to $F^\times$. Indeed the quotient by units is a subgroup of the free abelian group of fractional ideals, hence free. Equivalently one can work in the finitely generated group obtained by adjoining the finitely many needed values to the units, and split its free image in the fractional ideals by lifting a basis. Compose with the lift on $U$. The resulting integer assignment has value $k$ at $y$. Moreover

~~~math
             h_m\le d h(\theta)=H/k,\qquad
             1\le I(U,y)\mid k,\qquad k\le K/(m h_m).                \tag{3}
~~~

This gives the first assertion of (2).

## All signed sums at once

We show that the full binary partition and all product equalities on $D$ lift at the same $\beta$ after a small prime deletion. With $K\le 5S/4$, the [short relation count](two-ordinary-sumsets-at-exponents-one-and-a-multiple-of-the-bit-length.md#the-list-of-possible-lifts) gives at most $\exp((4\ln3+o(1))\rho m)$ candidate units. Retain only those meeting the preceding degree and measure bounds whose binary log support at length $m$ is at most $(5/2)\rho m$. These include all the needed lifts since their binary log support is at most $2K$.

In each candidate field take the signed sums $`D_0`$ at $\beta$, including zero. There are at most $e^{5\rho m}$ of them. Discard all $m$-bit primes dividing the norm of a nonzero element of either form

~~~math
           a-b,\qquad ab-cd,\qquad a,b,c,d\in D_0.
~~~

Every such norm has log magnitude $O(m\ln m)$ since each signed sum in embedding $\sigma$ has modulus at most $`m\max(1,|\sigma\beta|)^m`$. The log number of deleted primes is at most $(4\ln3+20)\rho m+o(m)$. The remaining primes preserve the entire set with zero and reflect all the product equalities. The same integer homomorphism as above now gives labels on $D$ with $g(y)=k$, proving the second assertion of (2) and the joint divisibility.

## Realizing the same integer in both tables

If the infimum of positive log measures of algebraic units is positive, (2) proves both uniform assertions. Otherwise fix $b\ge1$. Take a nontorsion unit $\alpha$ of least degree with $`0<H_0=\ln M(\alpha)<\rho/(2b)`$, and of least log measure among the qualifying units of this degree. Finiteness at bounded degree and measure gives the latter choice. Every positive power generates the original field, by taking the norm to that power field if it were proper. The norm would still be nontorsion with log measure at most $`H_0`$. Also $\alpha$ is primitive modulo torsion in its field, since a proper root up to torsion would have strictly smaller measure and at most the same degree.

Use the [large-order reductions](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) of the fixed unit $`\beta_0=\alpha^b`$ with $y$ of order above $\sqrt p$ and write $x$ for the reduction of $\alpha$. These lie in the prime field after excluding finitely many primes. At each large enough bit length the primes occur in positive proportion depending on $\alpha,b$. At this fixed unit, every equality of products of at most four signed sums on each side lifts by the norm estimate

~~~math
                         4m b H_0+O_{\alpha,b}(\ln m)<\ln p .
~~~

We may pad products by ones. The [binary size bounds (6)](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#lifting-two-unrelated-quotients) give

~~~math
                    mbH_0\le S\le mbH_0+O_{\alpha,b}(\ln m)
                                      \le \rho m .
~~~

The primitive coordinate at $\alpha$ gives an assignment on $D$ taking $y$ to $b$. For $U$ note that each $a\in U$ is a quotient of two members of $D$. Indeed the two-row sumset has size strictly below $`|B|^2`$, so two distinct ordered pairs have equal sum. Lift any such quotient at $`\beta_0`$. The four-factor comparison ensures uniqueness and all product equalities after clearing denominators. In particular this lifts $y$ to $`\beta_0`$. Hence both integers divide $b$.

To see that $b$ divides every allowed value on $U$, observe that $1,x,\ldots,x^b$ all belong to $U$. For each exponent $0\le i\le b$ the log size of $B+x^iB$ is at most $`mbH_0+O_{\alpha,b}(\ln m)`$ by embedding bounds and norm packing. Applying (1) to $x^i\cdot1=x^{i-1}\cdot x$ gives $g(y)=b g(x)$.

For $D$ use a single nonzero start $u$ with $u,xu,\ldots,x^b u\in D$. Here is the short argument for existence. In the field of $\alpha$ take $b$ independent choices $`v_0,\ldots,v_{b-1}`$ of binary sums of length $m-1$ at $`\beta_0`$. Record just

~~~math
                          (v_i-\alpha^i v_0)_{1\le i\lt b}.
~~~

The log number of inputs is at least $`b(m-1)bH_0`$, whereas the log number of records is at most $`(b-1)((m-1)bH_0+O_{\alpha,b}(\ln m))`$, by the same bounds. Two inputs with one record differ in their first coordinate. This difference reduces to a nonzero $u$. Its multiples by $x^i$ lie in $D$ for $`i<b`$ by subtraction, and multiplication by $x^b=y$ shifts the first signed sum one position within the available length. This also works at $b=1$ with an empty record.

The equal products $(x^i u)u=(x^{i-1}u)(xu)$ imply a common integer difference between successive labels. The last label minus the first is also $g(y)$ by $(x^b u)1=yu$. Thus

~~~math
                     g(y)=b\big(g(xu)-g(u)\big).
~~~

We have proved $I(D,y)=I(U,y)=b$. The [equivalence with exponential binary growth](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients) proves the assertions.
