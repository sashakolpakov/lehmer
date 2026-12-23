# Eliminating one random residue from a polynomial relation

## A uniform estimate with no degree cost in the time variable

Let $F$ be monic integral with unit constant term. Write $`m_\alpha`$ for the multiplicity of a distinct root $\alpha$. Suppose $H=\ln M(F)>0$, and fix an integer $q\ge2$. Let $E$ be the largest number of distinct expanding roots having the same $`q`$th power. Put $b=qH/E$. On the expanding roots use the probability measure

~~~math
                  \mu(\alpha)=m_\alpha\ln|\alpha|/H .
~~~

Use $m(P)$ for the logarithmic Mahler measure of a nonzero integer Laurent polynomial in any number of variables, with integration on the full unit torus. For $k$ residues $`a=(a_1,\ldots,a_k)`$ represented in $[0,q)$ define

~~~math
 \begin{aligned}
       P_a(X)&=P(X^q,X^{a_1},\ldots,X^{a_k}),
       \\ l_a(P)&=\sum_{\alpha}\mu(\alpha)
           \min\{1,\mathop{\mathrm{ord}}_\alpha P_a/m_\alpha\}.
 \end{aligned}
~~~

Take order $+\infty$ for the zero polynomial. Write the variables as $`T,Z_1,\ldots,Z_k`$, and measure degree in each variable by the difference of the largest and smallest exponents.

**Theorem.** Fix $k\ge1$ and $\epsilon>0$. Let $D\ge1$, $V\ge1$ and $`0<\rho\le1`$. There is a constant $A=A(k,\epsilon)$ such that if

~~~math
                 B=2+D+V+1/\rho,\qquad b\ge B^A ,
~~~

then for independent uniform residues,

~~~math
 \boxed{\displaystyle
     \Pr\{\exists P\ne0:\ m(P)\le V,\quad
             \deg_{Z_i} P\le D\ (1\le i\le k),\quad
                       l_a(P)\ge\rho\}
                   \le B^A q^{-1+\epsilon}.}                        \tag{1}
~~~

There is **no bound on the degree in $T$**. In particular at a unit $\alpha$ of positive log measure, a relation at $`(\alpha^q,\alpha^{a_1},\ldots,\alpha^{a_k})`$ counts with $\rho=1$ for its minimal polynomial $F$ by conjugacy. Keeping the fractional formulation allows the induction to work also for products, including repeated factors.

The proof uses polynomial bounds throughout. Write $`\mathop{\mathrm{poly}}(B)`$ for an upper bound $B^C$ with $C$ depending only on $k,\epsilon$. Only finitely many such bounds are used per induction step. We may suppose $`0<\epsilon<1`$ and $D$ integral. Fix an integer $r>4/\epsilon$.

## The induction hypothesis

For $k=0$ the single polynomial in $T$ satisfies $`m(P)\ge b\, l_a(P)`$ by the root formula. Indeed multiplicities are unchanged locally under $X\mapsto X^q$ at nonzero points. Summing over the distinct powered expanding roots $\beta$ gives

~~~math
 qH l_\varnothing(P)
 =\sum_\beta\ln|\beta|\sum_{\alpha^q=\beta}
       \min(m_\alpha,\mathop{\mathrm{ord}}_\beta P)
 \le E\,m(P).
~~~

The inner sum counts only roots of $F$. This proves the base case.

For the induction fix the first $k-1$ residues $u$, and write $`Z=(Z_1,\ldots,Z_{k-1})`$ and $`Y=Z_k`$. Require the following of $u$,

~~~math
      l_u(R)<\delta\quad\text{for all nonzero }R(T,Z)
                \text{ of measure and } Z\text{-degrees at most }B^{C_0}.
                                                                         \tag{2}
~~~

Here and below measure bounds mean logarithmic measures. Choose

~~~math
     \eta=\rho/(4D),\qquad \theta=\eta^{\,16r+8},\qquad
                    \delta=\theta\eta^2/(100D).
~~~

The constant $`C_0=C_0(k,\epsilon)`$ will cover the finitely many polynomial bounds proved below independently of (2). By induction, the cost in probability of imposing (2) is at most $`\mathop{\mathrm{poly}}(B)q^{-1+\epsilon}`$ provided $b$ exceeds a sufficiently large power of $B$.

Let $S$ be the possible last residues $a$ in (1). For each such $a$ choose a witness and factor it over the integer Laurent ring. All factors have nonnegative log measure by iterated Jensen, and degrees add. The whole part independent of $Y$ has loss below $\delta$ by (2). Loss is subadditive on products. Thus one irreducible factor $P^{(a)}(T,Z,Y)$ of positive $Y$-degree has loss at least $(\rho-\delta)/D$. Normalize it to have smallest $Y$-exponent zero. It has log measure at most $V$ and degrees at most $D$ outside $T$. At the roots in the set

~~~math
   E_a=\{\alpha:\mathop{\mathrm{ord}}_\alpha
        P^{(a)}(X^q,X^u,X^a)\ge\eta m_\alpha\}
~~~

its specialization vanishes to the indicated fractional order. We have $`\mu(E_a)\ge\eta`$ by splitting the average on this set and its complement. In this notation $X^u$ denotes the tuple of powers.

We work with roots of these irreducibles in an algebraic closure of $K=\mathbb Q(T,Z)$. We use the [one-variable Mahler bound and power formulas](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md). For a nonzero algebraic function $U$ let $`m_U`$ be the log measure of its primitive minimal polynomial over the Laurent ring. If $U,U'$ are roots of two of our factors, $U/U'$ has degree at most $D^2$ over $K$. Consequently either

~~~math
                   m_{U/U'}\ge c/D^2
~~~

for an absolute $c>0$, or

~~~math
            (U/U')^M=T^e Z^v,\qquad 1\le M\le 2D^4                 \tag{3}
~~~

with integer exponents. We call two residues related if (3) holds for **at least one pair** of their roots.

## Bounding the number of related residues

Fix a reference residue $`a_0`$ and $M$ as in (3). Write $G$ for the primitive minimal polynomial of the $`M`$th power of a root of $`P^{(a_0)}`$. It is independent of the chosen root. The polynomial formed by powering all roots, with leading coefficient raised to $M$, is primitive and equals a power of $G$ up to a Laurent unit. Thus

~~~math
      \deg_Y G\le D,\qquad \deg_{Z_i}G\le MD,\qquad m(G)\le MV .
~~~

For a related residue $a$ take $U$ above $a$ and $U'$ above $`a_0`$ in (3). Its corresponding minimal polynomial is $G(T,Z,T^{-e}Z^{-v}Y)$ up to a Laurent unit. Comparing one monomial in the leading and one in the constant coefficient, before and after this substitution, gives $`|v_i|\le 2MD`$. We need no bound on $e$.

Fix $v$. At each $`\alpha\in E_a`$ we have

~~~math
  \mathop{\mathrm{ord}}_\alpha
        G(X^q,X^u,X^{Ma-qe-v\cdot u})\ge\eta m_\alpha/D.             \tag{4}
~~~

Indeed the powered polynomial at $X^{Ma}$ is, up to sign, the product of $P^{(a)}$ evaluated at the $M$ rotations of $X^a$, hence has at least the original order. Its exponent as a power of the minimal polynomial is at most $D$. All Laurent units have order zero here.

Take a fixed nonzero coefficient of $G$ in $Y$. Its measure is at most $MV+D\ln2$ by the elementary univariate coefficient bound integrated over the base variables. By (2) the set where this coefficient specializes to order at least $`\eta m_\alpha/D`$ has mass at most $\delta D/\eta\le\eta/2$.

At every remaining $\alpha$ divide all the specialized coefficients by their largest common power of $X-\alpha$ and set $X=\alpha$. We obtain one nonzero polynomial of degree at most $D$ in $Y$. By (4), for each related $a$ with this $M,v$ and $`\alpha\in E_a`$, one root is $\alpha^{Ma-qe-v\cdot u}$. Distinct exponents give distinct values since $`|\alpha|>1`$. Each exponent allows at most $M$ residues $a$ modulo $q$. Integrate this count over the remaining roots. Each such $a$ contributes at least $\eta/2$, hence there are at most $2DM/\eta$ choices. Summing over $M,v$ proves that each residue is related to at most $`\mathop{\mathrm{poly}}(B)`$ others.

By greedy deletion there is consequently a subset $`S_0\subseteq S`$ of size $`N\ge |S|/\mathop{\mathrm{poly}}(B)`$ with no two distinct entries related.

## Finding simultaneous specializations

Unless $N$ is polynomially bounded in $B$, there is $`S_1\subseteq S_0`$ of size at least $N^{1/2}/2$ such that

~~~math
         \mu\left(\bigcap_{a\in J} E_a\right)\ge\theta
                      \quad( J\subseteq S_1,\ 1\le |J|\le2r).       \tag{5}
~~~

To see this, take $l=\lfloor\ln N/(2\ln(1/\eta))\rfloor$ independent samples from $\mu$. We can suppose $N\ge\eta^{-4}$, so $l\ge\ln N/(4\ln(1/\eta))$. Keep the residues hit by all samples. The expected number kept is at least $N\eta^l\ge\sqrt N$. The expected number of retained sets of size at most $2r$ violating (5) is at most $`2r N^{2r}\theta^l<1`$. Delete one residue per violation for a sample with at least the expected difference.

## Encoding several independent digits

Take an integer $L\ge2$ of size $`\mathop{\mathrm{poly}}(B)`$, large enough that

~~~math
                 L-1>4c^{-1} D^{2r+5} V .
~~~

We claim the map from $`S_1^r`$ to $\mathbb Z/q$ given by

~~~math
                     (a_i)_{i=0}^{r-1}\mapsto\sum_i L^i a_i
~~~

is injective. Suppose two different words give the same residue. Delete equal positions, retain the set of differing positions $I$, put $j=\max I$ and write

~~~math
             \sum_{i\in I}L^i(a_i-a'_i)=qe .
~~~

For each $i\in I$, power $`P^{(a_i)}`$ and the reversal in $Y$ of $`P^{(a'_i)}`$ by $L^i$ on their roots, with their leading coefficients raised to the same power. Form a polynomial $`D_*(Y)`$ with all products of these roots by successive pairwise operations

~~~math
      (A\odot B_1)(Y)=
            \mathop{\mathrm{Res}}_W\big(A(W),W^{\deg B_1} B_1(Y/W)\big),
~~~

where degrees are in the root variable. Put $`R(T,Z)=D_*(T^e)`$. Its degree in each $Z$ variable is $`\mathop{\mathrm{poly}}(B)`$ by the multihomogeneous degree of each resultant. Indeed each powering multiplies this bound by at most $L^r$, and the other resultants have degrees in their input coefficients bounded by $D^{2r}$, with at most $2r-1$ operations. Similarly $`m(D_*)\le\mathop{\mathrm{poly}}(B)`$ by the product inequality. If $R\ne0$, then $`m(R)\le m(D_*)+D^{2r}\ln2`$ by evaluation at modulus one.

For every $\alpha$ in the common set (5) for the participating residues, $R(X^q,X^u)$ has order at least $`\eta m_\alpha`$. Work modulo $`(X-\alpha)^{\lceil\eta m_\alpha\rceil}`$. Each input polynomial has the specified unit root, unchanged under specialization except for the corresponding powering or inversion. The product operation preserves a specified root product. Indeed for input roots $U,U'$ the two polynomials in the resultant at $Y=UU'$ both vanish at $W=U$, so their resultant vanishes by its Bézout identity, also over this quotient ring. The final specified product is $X^{qe}$. This proves the order assertion, including at specializations where leading coefficients vanish.

If $R\ne0$, then $`l_u(R)\ge\theta\eta>\delta`$, contrary to (2). Thus $R=0$ identically. Over the algebraic closure of $K$ this gives roots $`U_i,U'_i`$ of the respective irreducibles satisfying

~~~math
            (U_j/U'_j)^{L^j}
            =T^e \prod_{i\in I,\ i\lt j}(U'_i/U_i)^{L^i}.              \tag{6}
~~~

The left side has primitive minimal polynomial of log measure at least $c L^j/D^4$. Indeed the ratio has degree at most $D^2$ and measure at least $c/D^2$ by exclusion of (3). The full polynomial on powering has log measure multiplied by $L^j$ and is a power of the minimal polynomial with exponent at most $D^2$.

On the right, $T^e$ has degree one and measure zero. By the product inequality the minimal polynomial has log measure at most

~~~math
          2D^{2r} V\sum_{i\lt j} L^i
                \le 2D^{2r} V L^j/(L-1) < c L^j/D^4 .
~~~

Here a product of $l$ factors of degrees at most $D$ has the sum of their individual log measures multiplied by at most $D^{l-1}$ as an upper bound, by iterating the resultant and using nonnegative measure of the complementary factors. A Laurent monomial multiplier leaves this estimate unchanged. This contradiction proves injectivity.

It follows that $`|S_1|\le q^{1/r}`$, hence $`|S|\le\mathop{\mathrm{poly}}(B)q^{2/r}`$ in all cases. This bounds the conditional probability on every base satisfying (2). The bounds on the coefficients of $G$ and on $R$ specify only polynomial requirements for $`B^{C_0}`$, so fixing $`C_0`$ and then increasing $A$ covers both the induction cost and the conditional estimate. This proves (1).
