# A linear rank formula for subset sums on a grid

## The finite prediction

Assume uniform exponential growth for ordinary subset sums in prime cycles fails. Use the inputs of the [overlap theorem (1)–(3)](the-overlap-and-every-other-block-in-one-prime-cycle.md#a-necessary-configuration-for-failure). In particular $x$ lies in a prime field, $m$ is the block length, $A$ is the set of subset sums of $1,x,\ldots,x^{m-1}$, $`S=\ln|A|`$, $s=S/m\to0$, and

~~~math
        W=x^m,\qquad D=(A-A)\cap W^{-1}(A-A),\qquad
        L=\ln(1/s),\qquad R=\lfloor L^{1/6}\rfloor .
~~~

We give a single rank formula that holds on all these inputs, with no further choice of the prime or multiplier. Every $1\le q\le R$ divides $m$ by the factorial in the construction. Put $b=m/q$ and $V=x^b$.

Take a polynomial matrix $M(Z)$ over $`\mathbb F_p`$ with $r$ rows and $k$ columns, where $1\le r,k\le R$, and degree at most $qR$. Each scalar coefficient can be any value

~~~math
       f(x),\qquad f\in\mathbb Z[T],\qquad
       \deg f\le m/L,\quad \|f\|_1\le\exp(s^{-\gamma/2}),              \tag{1}
~~~

including zero. Here $\gamma$ is the absolute positive constant in the overlap theorem. Thus fixed integer matrices of polynomials are included, and even the coefficients can use short shifts.

For each input $i$, choose $`X_i=D`$ or $`X_i=A`$. Put $`l_i=q`$ or $`l_i=2q`$ respectively. Form the following list of **formal vector polynomials**, writing $`M_i`$ for the $`i`$th column,

~~~math
                Z^j M_i(Z),\qquad
                  1\le i\le k,\quad 0\le j\lt l_i .
~~~

Let $`d_*`$ be their rank over $`\mathbb F_p`$, using a separate coordinate for every row and power of $Z$. In particular $Z$ has not yet been evaluated. For fixed integer entries and a fixed grid this is just the rational rank for all sufficiently large primes.

**Theorem.** Uniformly for all the choices above, writing $`X=\prod_i X_i`$,

~~~math
   \boxed{\begin{aligned}
       \ln|M(V)X|&=\frac{S}{2q}d_*+O(R^3 S/L),
       \\ \ln\max_y\#\{u\in X:M(V)u=y\}
              &=\ln|X|-\frac{S}{2q}d_*+O(R^3 S/L).
   \end{aligned}}                                                       \tag{2}
~~~

The error is $o(S/q)$, smaller than one unit of rank. The second line bounds every fiber, including the zero fiber whenever it is present. For independent uniform samples of **distinct elements** of $`X_i`$, the negative log largest atom and the Shannon entropy of the output obey the first formula as well.

For instance, for $0\le t\le qR$ take a single row $(1,Z^t)$ and two copies of $A$. The rank is $2q+\min(t,2q)$, so

~~~math
       \ln|A+x^{tb}A|
             =S\left(1+\min\left(\frac{t}{2q},1\right)\right)
                      +O(R^3 S/L).                                   \tag{3}
~~~

More generally, for a row of monomials the rank is the cardinality of the union of the corresponding translated integer intervals. For a row $(1,f(Z))$ with nonzero $f$ and two copies of $A$, (3) still holds with $t=\deg f$. Indeed a polynomial multiple $f g$ of degree below $2q$ has $`\deg g<2q-t`$. The degree here is taken after evaluating the scalar coefficients of $f$ by (1).

Another example uses three independent draws $a,b',c$ from $A$. The map

~~~math
              (a,b',c)\longmapsto
                         (a+Wb',\, b'+Wc)
~~~

has log support $3S+O(R^3 S/L)$ and largest log fiber $O(R^3 S/L)$. At $q=1$ the six formal columns are independent. Indeed a relation would require three polynomials $u,v,w$ of degree below two with $u+Zv=v+Zw=0$, hence $u=Z^2w$ and all three vanish. Each output alone has log support $3S/2+O(R^3 S/L)$. Thus even though the sums share $b'$, their mutual information is $O(R^3 S/L)$ for these draws.

The theorem gives a necessary configuration in a prime cycle under failure. To deduce growth, one could exclude this simultaneous rank behavior for multipliers of the stated order as $s\to0$. We have no such exclusion yet.

## An enlarged overlap

Write $`A_u`$ for the subset sums in the first $u$ positions. In this proof put $E=S/2$ and $\epsilon=E/L$. Equation (9) of the [overlap estimates](the-overlap-and-every-other-block-in-one-prime-cycle.md#lengths-from-one-block-to-any-fixed-multiple) and their transfer give

~~~math
     \ln|h A_u|=(1+u/m)E+O(\epsilon)
               \qquad(m\le u\le 6m,\ 1\le h\le\exp(s^{-\gamma})).
                                                                         \tag{4}
~~~

Indeed their parameter $mH$ differs from $E$ by $O(\epsilon)$ by (6) there. We will apply (4) with enough slack for additions and subtractions.

Define

~~~math
       D'=(A_{2m}-A_{2m})\cap W^{-2}(A_{2m}-A_{2m}),
       \qquad u_0=\lfloor m/L\rfloor,\qquad
       U=\bigcup_{j=0}^{u_0}x^j D'.
~~~

Here $D\subseteq D'$ by extending both the positive and negative representatives by zeros. For any $1\le h\le\exp(s^{-\gamma}/2)$,

~~~math
                       \ln|hU|=E+O(\epsilon).                       \tag{5}
~~~

Indeed every member of $hU$ has two representations with coefficients bounded by $h$, one on $`[0,2m+u_0)`$ and one on $`[-2m,u_0)`$. For each $`w\in A_{4m+u_0}`$ fix one representation $a+W^2 a'$ with $`a,a'\in A_{2m+u_0}`$. The map from pairs $(y,w)$ with $y\in hU$ to $(a-W^2 y,a'+y)$ is one-to-one. Thus

~~~math
           |hU|\,|A_{4m+u_0}|\le |(2h+1)A_{2m+u_0}|^2 .
~~~

This and (4) give the upper bound. The lower bound uses $`\ln |D|=E+O(\epsilon)`$ from the overlap estimates. In what follows, $h$ and any bounded or polynomial-in-$`R`$ multiples used in the same argument are taken within (5). All applications below have $h\le\exp(3s^{-\gamma/2})$ for large $m$.

By (2) of the overlap theorem the log size of the image of $D^a$ under the sum with weights $1,W,\ldots,W^{a-1}$ is at least $aE-O(a\epsilon)$ for $1\le a\le 4R$. For this same map on $(hU)^a$ the largest log fiber is $O(a\epsilon)$. To see this, add one tuple from $D^a$ for every distinct image of $D^a$ to a single fiber. The translates are disjoint and fit in $((h+1)U)^a$. In particular,

~~~math
        \ln\#\{(y,z)\in(hU)^2:y+Wz=v\}\le O(\epsilon)                \tag{6}
~~~

for every $v$ with nonempty fiber.

## A set of one grid unit

Define the symmetric set

~~~math
        C=(A_{m+b}-A_{m+b})\cap W^{-2}(A_{m+b}-A_{m+b}),
         \qquad C^+=\bigcup_{j=0}^{u_0} x^j C .
~~~

For every $`0\le i<q`$ we have $V^i C\subseteq D'$. In fact both representations still fit in the two defining intervals for $D'$ since $ib\le m-b$. Thus $V^i C^+\subseteq U$. Also

~~~math
               \ln |C|\ge 2 S_{m+b}-S_{3m+b}=E/q+O(\epsilon)          \tag{7}
~~~

by subtracting one tuple from the largest fiber on $`A_{m+b}^2`$ of the sum with weights $1,W^2$.

For $Y=h C^+$ consider the map

~~~math
                   (y_i)_{0\le i\lt q}\longmapsto
                                 \sum_{i=0}^{q-1} V^i y_i .
~~~

Each fiber on $Y^q$ has log size $O(q\epsilon)$. Fix the total and multiply by $V^{q-1}$. This writes a known value as

~~~math
                      V^{q-1}y_0+
                               W\sum_{i=1}^{q-1} V^{i-1} y_i.
~~~

Both entries are in $qhU$. By (6) there are at most $\exp(O(\epsilon))$ choices of the first entry, hence of $`y_0`$. Subtract and divide the original total by $V$ and repeat with the shorter list. Each step uses (6) with the same bound. Since the image lies in $qhU$, (5) and (7) now show

~~~math
             \ln |h C^+|=E/q+O(\epsilon),\qquad
             \ln |C|=E/q+O(\epsilon).                                \tag{8}
~~~

The map summing up to $q(R+2)$ such entries with weights $V^i$ has log fibers $O(q(R+2)\epsilon)$. Pad by zeros to a multiple of $q$, group into blocks of $q$, and first recover the block outputs by the bound following (5), since $V^q=W$. Then apply the preceding argument within each block.

## Replacing the two original sets

Put

~~~math
               Z_l=\sum_{i=0}^{l-1} V^i C
                           \qquad(l=q,2q).
~~~

By (7)–(8) and the bounds on fibers, $`\ln|Z_l|=lE/q+O(q\epsilon)`$. Also $`Z_q\subseteq qD'`$ and $`Z_{2q}=Z_q+W Z_q`$. We claim

~~~math
          \ln|D\pm Z_q|\le E+O(\epsilon),\qquad
          \ln|A\pm Z_{2q}|\le 2E+O(\epsilon).                       \tag{9}
~~~

The first inclusion bound follows directly from (5). For the second, $A+D+WD$ lies in a translate of $5A$ by the definition of $D$. In either of the two summands $D,WD$ one can replace $D$ by $`Z_q`$ at an extra log cost $O(\epsilon)$, by the first estimate and the elementary inequality

~~~math
                         |B+C_1|\,|C_2|
                               \le |B+C_2|\,|C_1-C_2|.
~~~

For this inequality choose one decomposition $b+c$ of each point on the left, and output $`(b+c_2,c-c_2)`$ for each $`c_2\in C_2`$. This proves (9).

If $`Y=\prod_i Z_{l_i}`$, then $`\ln|X|,\ln|Y|`$ and $`\ln|X\pm Y|`$ all agree to $O(kq\epsilon)$. The assertion about the minus and plus sets uses symmetry of $Y$. For every linear map $F$ we have

~~~math
       |F(X)|\,|Y|\le |F(Y)|\,|X-Y|,\qquad
       |F(Y)|\,|X|\le |F(X)|\,|X-Y| .
~~~

For example choose one $x$ per image in $F(X)$, and output $(F(y),x-y)$ for each $y$. Hence replacing the input set changes the log support by at most $O(kq\epsilon)$.

## Taking the rank before evaluation

Apply the last conclusion with $F=M(V)$. On $Y$ its output is obtained by applying the formal coefficient matrix in the theorem to $`\sum_i l_i`$ independently varying elements of $C$, followed by evaluation at $V$ in each output row. Before evaluation choose $`d_*`$ independent columns. Setting other input entries to zero gives at least $`|C|^{d_*}`$ different coefficient lists. Projecting to $`d_*`$ independent scalar rows is injective on the image. Each of these rows takes values in $h C^+$ with $h\le 2kq\exp(s^{-\gamma/2})$, by expanding the polynomials in (1) and using symmetry. The log count before evaluation is therefore

~~~math
                    d_* E/q + O(d_*\epsilon)
~~~

by (8). Evaluation can decrease this by at most $O(r q(R+2)\epsilon)$ by the last assertion following (8). Since $`d_*\le 2kq`$, this proves the first line of (2).

Finally $`\ln|X+X|\le\ln|X|+O(k\epsilon)`$ by (4) and (5). Translate a largest fiber by one input for every distinct image of $X$. These translates are disjoint in $X+X$. This bounds the largest fiber by $`|X+X|/|F(X)|`$, and the average fiber gives the reverse bound with $`|X|`$ in place of $`|X+X|`$. This proves the second line. Dividing the peak by $`|X|`$ and bounding entropy between negative log largest atom and log support proves the probability statement.

## Arbitrary positions and separated intervals

The positions in a sum of translates can be arbitrary integers. For a list of $k\le R$ pairs $`(t_i,X_i)`$ with $`0\le t_i\le Rm`$, $`X_i\in\{A,D\}`$, put $`w_i=2m`$ for $A$, $`w_i=m`$ for $D$. Use integer points in half-open intervals. Then

~~~math
  \boxed{\displaystyle
     \ln\left|\sum_{i=1}^k x^{t_i} X_i\right|
        =\frac{S}{2m}\left|\bigcup_{i=1}^k[t_i,t_i+w_i)\right|
                    +O(kS/R).}                                      \tag{10}
~~~

In particular the error is $o(S)$ for fixed $k$. For $q=R$ round every start down to a multiple of $b$. This changes the union size by at most $2kb$. For a single term, replacing it by this rounded translate changes the log size of the whole sum by at most $O(S/R)$. Indeed the difference of a set and its translate by $0\le j\le b$ has log size at most its own log size plus $O(S/R)$. For $A$ use $`2A_{m+b}`$ up to translation and (4). For $D$ repeat (5) with $`u_0=b`$, using $h=2$. This gives $E+(b/m)E+O(\epsilon)$. Apply the set inequality following (9) in both directions. The rounded sum is a single row in (2), whose rank is the rounded union size divided by $b$. This proves (10).

In particular take a nonempty set of positions $I\subseteq[0,Cm)$ which is a union of disjoint integer intervals of lengths at least $m$, for fixed $C$. Define $`A_I`$ by taking ordinary binary digits on just those positions. There is a formula for its count using **only the lengths and gaps**,

~~~math
        \boxed{\displaystyle
          \ln|A_I|=\frac{S}{2m}|I+[0,m)|+O_C(S/R).}                  \tag{11}
~~~

Cover each interval of length $l$ by length-$`m`$ blocks inside the interval, starting at its left endpoint, continuing at spacing $m$ and finishing with a block flush against its right endpoint if necessary. Every position is covered at most twice. The sum of the corresponding translated copies of $A$ contains $`A_I`$ and lies in $`2A_I`$. Its interval union in (10) is exactly $I+[0,m)$. To compare $`|2A_I|`$ with $`|A_I|`$, replace the contribution $`A_l`$ of each disjoint interval in turn by $`2A_l`$, keeping its shift. The factor is at most $`|2A_l-A_l|/|A_l|=|3A_l|/|A_l|`$ by the same set inequality. Its log is $`O_C(\epsilon)`$ by (4) with $6m$ replaced by $(C+1)m$. This proves (11).

Equivalently the first interval contributes its length plus $m$ to the size on the right of (11). Each subsequent interval contributes its length plus the **smaller** of the preceding gap and $m$. This counts all binary sums at the specified positions, without requiring independent draws from distinct block readings.
