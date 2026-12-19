# Interleaving the local depths at a powered multiplier

The elementary comparison between the ordinary log supports at $x^q$ and $x$ loses a factor $q$. Two improvements are available. A single ordinary fiber estimate at $x$ pays simultaneously for several different depths at $x^q$. Also, **only the log measure term needs the full power loss** in a determinant upper bound. The remaining term grows at most logarithmically in the stride. These statements work at the original prime without any exceptional set.

## Two bounds from one polynomial

Take an odd prime $p$, $n=\lceil\log_2p\rceil$, and $x\ne0$ in $\mathbb F_p$. At any nonzero $y$ let $S_t(y)$ be the natural log of the number of different remainders of width-$`n`$ binary polynomials modulo $\mathfrak m_y^t$, where $\mathfrak m_y=(p,X-y)$ uses any integer lift. Thus $S_0=0$ and $S_1$ counts ordinary subset sums logarithmically. Write

~~~math
             a=S_1(x)/n,\qquad L=\ln(1/a).
~~~

Suppose $a$ sufficiently small, fixing any $B\ge2$. There is **one** monic polynomial $F$ in $\mathbb Z[X]$ with unit constant term, $F(x)=0\bmod p$, working for every positive integer $q$ prime to $p$. Constants may depend on $B$.

For each $q$ put $y=x^q$. Form monic polynomials $G_j$ for $1\le j\le q$ as follows. At $w\ne0$ give $G_j$ the $`j`$th largest multiplicity among the $q$ complex preimages $z^q=w$ in $F$, including zeros. The polynomials are integral by Galois invariance and integrality, with $G_j=1$ allowed. Use $\nu_y$ for order at $\mathfrak m_y$, with $\nu_y(0)=+\infty$. List the orders $\nu_z(F)$ for the $q$ distinct roots $z^q=y$ in $\overline{\mathbb F}_p$ in nonincreasing order. For such a root take order in $(p,P_z)$, where $P_z$ is any monic integral lift of its minimal polynomial over $\mathbb F_p$. Write these numbers as $v_j$ and put

~~~math
              t_j=\max\{v_j,\nu_y(G_j)\},\qquad H_j=\ln M(G_j).
~~~

Then the original ordinary support satisfies

~~~math
  \boxed{\displaystyle
          S_1(x)+na^B\ \ge\ \frac1q\sum_{j=1}^q S_{t_j}(x^q).}       \tag{1}
~~~

In particular at $q=2$ write $c=\nu_x(F)$, $d=\nu_{-x}(F)$ and $b=\nu_x(\gcd(F(X),F(-X)))$. The two depths in (1) are exactly

~~~math
                        c+d-b,\qquad \min(c,d).                        \tag{2}
~~~

Indeed $G_1(X^2)$ and $G_2(X^2)$ are the monic lcm and gcd respectively. Substitution preserves the local order because $2x\ne0$ modulo $p$. In particular, if $F(-x)=0\bmod p$, then $S_1(x^2)\le S_1(x)+na^B$.

Put $u=\nu_y(G_1)\ge1$ and for each $t\ge1$ put $r=\lceil t/u\rceil$. The second estimate is

~~~math
  \boxed{\displaystyle
       \frac{S_t(x^q)}{n}
           \le r H_1+
              C_B r^2 a\left(1+\frac{\ln q}{L}\right).}               \tag{3}
~~~

Here $H_1\le q\ln M(F)$. The sharper $H_1$ keeps each powered root with its maximum multiplicity, which can be much smaller than its summed multiplicity. Even when just one depth in (1) is positive, (3) separates expansion from the rest of the cost.

## What an ordinary fiber gives

Take $F$ to be the primitive gcd of the rows of the greatest-rank minimizing lattice of evaluation at $x$ at threshold $(B+2)L$, with positive leading sign. The [threshold and gcd construction (3)–(4)](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#a-polynomial-at-each-reading) uses only the individual ordinary rate for this estimate. It gives the claimed end coefficients and marking, and, with $D_F(k)$ the log volume of the first $k$ shifts and $d_F=\deg F$,

~~~math
      d_F+D_F(4n)\ll_B na,\qquad
      d_F\ll_B na/L.                                                    \tag{4}
~~~

The second inequality also follows directly since $d_F$ is at most the codimension and its price per coordinate is $(B+2)L$. The [projection argument](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#the-number-of-possible-lifted-words) gives at most $e^{na^B}$ possible integer remainders modulo $F$ in each ordinary fiber. Neither fact needs a cyclotomic exclusion or a bound on the order of $x$.

In particular the log support modulo $F$ of the binary word of width $qn$ is at most $q(S_1(x)+na^B)$ by splitting into consecutive blocks. We next give two uses of the other splitting, into residue classes of positions modulo $q$.

## The last nonzero residue class

Suppose $1\le j\le q$ and

~~~math
                F(X)\mid\sum_{i=0}^{j-1} X^i A_i(X^q)               \tag{5}
~~~

for integer polynomials $A_i$. We claim

~~~math
      G_j\mid A_{j-1},\qquad
            A_{j-1}\in\mathfrak m_y^{v_j}.                             \tag{6}
~~~

Indeed if $w$ has multiplicity $b>0$ in $G_j$, choose $j$ distinct roots $z$ of $F$ with $z^q=w$, each of multiplicity at least $b$. For each substitute $X=z(1+V/w)^{1/q}$ into (5) over $\mathbb C[[V]]$. The right side is zero modulo $V^b$. The matrix in the unknowns $A_i(w+V)$ is invertible over that ring since the constant term of its determinant is a nonzero Vandermonde determinant. Thus $(T-w)^b$ divides $A_{j-1}(T)$. This proves divisibility by $G_j$, also over the integers by monic division.

If $v_j>0$, choose $j$ distinct field roots $z$ in its definition. Set $A=\mathbb Z[T]/\mathfrak m_y^{v_j}$ and let $A'=A[U]/(f)$ where $f$ is a monic lift of an irreducible polynomial defining a finite extension of $\mathbb F_p$ containing all the roots. Then $A'$ is free over $A$, and $\mathfrak m_y A'$ is nilpotent with field quotient. In $A'$ there is for each root a solution $Z$ of $Z^q=T$ reducing to $z$. Indeed lift one ideal power at a time by the invertible derivative $qz^{q-1}$. Substitution $X=Z$ kills $F$ in this ring since $P_z(Z)$ reduces to zero. The same Vandermonde matrix on these $Z$ is invertible since its determinant is a unit modulo the unique maximal ideal. The inclusion $A\subset A'$ gives the second assertion of (6). In particular $A_{j-1}$ vanishes through depth $t_j$.

In each class of positions $i$ independently take one binary word of width $n$ per different reading at $y$ at depth $t_{i+1}$. The interleavings are all distinct modulo $F$. Otherwise subtract two such words, take the last class in which they differ and use (6), contradicting the representative choice. Comparing with the consecutive-block upper bound proves (1).

## Distributing the excess over all powered polynomials

For $W>d_F$ let $V_W(F)=D_F(W-d_F)$ and define $V_W(1)=0$. We have

~~~math
          V_{qW}(F)\ge\sum_{j=1}^q V_W(G_j).                          \tag{7}
~~~

This works for every $q$, even when $qd_F>W$. It generalizes the volume part of the [parity inequality (3)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality).

For details take the remainder columns of the $qW$ monomials modulo $F$ in its power basis. Their squared maximal minors sum to $\exp(2V_{qW}(F))$ by [complementary minors (4)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality). Work over $\mathbb Q$ and filter the column space by successively adjoining the columns in classes $0,1,\ldots,q-1$ modulo $q$. When class $j-1$ is added, its first $d_j=\deg G_j$ columns are independent in the new quotient by (6). Since $\sum_jd_j=d_F$ and the entire space has dimension $d_F$, each quotient has exactly this dimension. The map from polynomials of degree below $W$ to the $`j`$th quotient given by $A\mapsto X^{j-1}A(X^q)$ has kernel contained in the multiples of $G_j$ by (6) after clearing denominators. Equality follows by dimension.

The selected initial columns give a basis of the whole space whose determinant is a nonzero integer. Select instead any $d_j$ columns in each class. The change from the initial basis has block triangular matrix with diagonal blocks the corresponding remainder minors for $G_j$ at width $W$. Multiply determinants and sum their squares over these choices. Since the initial determinant has modulus at least one, the result proves (7).

Write $H=\ln M(F)$ and $E_F(k)=D_F(k)-kH$, with analogous notation for the $G_j$. Each excess is nonnegative and nondecreasing by Jensen on the orthogonalized shifts. The degree identity above has the measure counterpart $\sum_j H_j=qH$ by the root formula. Consequently (7) implies

~~~math
 \sum_j E_{G_j}(W-d_j)
         \le E_F(qW-d_F)+\sum_j d_j H_j-d_F H
         \le E_F(qW)+d_F H_1.                                         \tag{8}
~~~

Here we used $G_j\mid G_1$. The [comparison of widths (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) applied at $n$ and $2qn$ gives

~~~math
       E_F(2qn)\ll (E_F(n)+d_F)
                    \frac{\ln(2qn/d_F)}{\ln(n/d_F)}
            \ll_B na\left(1+\frac{\ln q}{L}\right).                   \tag{9}
~~~

Indeed $n/d_F$ is sufficiently large by (4). Thus the sum of the excesses at $n$ is controlled by (8) with $W=2n$, since $2n-d_j\ge n$.

## Returning to any depth

In (3) we can assume $rH_1\le1$ and $r^2a\le c_B$ for a sufficiently small constant, since otherwise the result follows from $S_t\le n\ln2$. In particular $rd_1<n/2$. Apply the [power estimate (5)](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) to $G_1$ at $k=\lceil n/r\rceil$. By (4), (8) and (9),

~~~math
  \begin{aligned}
     D_{G_1^r}(n-rd_1)
          &\le r^2(kH_1+E_{G_1}(k)+d_1/2)
          \\ &\le nrH_1+ O_B\left(nr^2 a\left(1+\frac{\ln q}{L}\right)\right).
  \end{aligned}
~~~

For the rounding term $r^2H_1$ use $na\ge\ln2$. Now $G_1(X^q)$ is divisible by $F(X)$ and substitution preserves local order as $p\nmid q$, proving $u\ge1$. All shifts of $G_1^r$ give relations for the desired reading at depth $t$. The [projected cube estimate (5)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) bounds $S_t(y)$ above by the displayed log volume plus

~~~math
               rd_1\ln2+\tfrac12\ln\binom n{rd_1}\ll_B rna.
~~~

Indeed $d_1\le d_F\ll_B na/L$, and $z\ln(\mathrm e n/z)$ increases for $z\le n$. This proves (3). When $H_1\le1$, the same proof works at any $j$ with $\nu_y(G_j)>0$, replacing $H_1,u$ in (3) by $H_j,\nu_y(G_j)$. The assumption keeps the last error in (8) bounded by $d_F$.

## Using a fast power

For $x$ of order at least $n$ there is a stride $q\ll(\ln n)^7$ from [the adaptive choice (1)](choosing-the-next-squaring-from-the-current-depth.md) for which, setting $U=\sqrt{\ln\ln n}$ and $f(z)=z^2\ln(1+z^{-2})$ for $z>0$ and $f(0)=0$, one has

~~~math
                  S_t(x^q)/n\gg f(t/U) \quad(t\ge1).
~~~

Use the joint version of that estimate. By (1), at this very stride,

~~~math
             a\gg\frac1q\sum_{j=1}^q f(t_j/U).                        \tag{10}
~~~

Thus there is no power loss if a fixed proportion of the $q$ depths reach $U$. Independently, (3) at $t=u$ gives

~~~math
             H_1+C_B a(1+\ln q/L)\gg f(u/U).                         \tag{11}
~~~

For example along a sequence with $a=o((\ln\ln\ln n/\ln\ln n)^2)$, the second term here is $o(f(1/U))$ since $L\ge\ln\ln\ln n$ eventually. Hence a positive absolute fraction of the prescribed lower bound at depth $u$ must be paid in log measure.

In general the depths in (10) may be concentrated in the first entry, and $H_1$ in (11) may grow linearly with $q$. The estimates do not yet imply a positive absolute rate at every original multiplier.
