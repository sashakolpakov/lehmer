# The rank of sign patterns in a butterfly network

## An entropy bound for arbitrary sign laws

Let $L\ge1$, $w=2^L$ and $g=Lw/2$. Index the $w$ wires at each level $0,\ldots,L$ by bit strings of length $L$. In layer $b$, for $1\le b\le L$, a gate takes the two signs on level $b-1$ at a pair of indices differing just in bit $b$ and gives two signs at the same indices on level $b$. Thus there are $g$ gates. Equivalently the last layer connects corresponding outputs of two disjoint copies of the network of depth $L-1$.

A configuration is legal if the four signs at each gate have product one. The two input signs therefore have the same product as the two output signs. Call this common value the gate product.

**Theorem.** Let $B$ be any nonempty set of legal configurations on all the wires. Write $r$ for their rank over $\mathbb Q$. Under any law on $B$ write $\mathsf H(X)$ for the entropy in nats of the configuration. Then

~~~math
     \boxed{\displaystyle
        \mathsf H(X)-a r\le \frac{(L+4)w}{4}(\ln2-a)
        \qquad\left(\ln\frac{1+\sqrt3}{2}\le a\le\ln2\right).}      \tag{1}
~~~

In this range the leading term is sharp,

~~~math
          \lim_{L\to\infty}\max_B\frac{\ln|B|-a r}{g}
                                  =\frac{\ln2-a}{2}.                 \tag{2}
~~~

At $a=1/3$ the answer is less than $0.180$. We also give [a bound retaining each local rank](#a-bound-retaining-each-local-rank) for use at other prices.

## Exposing four signs at a time

Expose the input level in pairs of the first matching. On each internal level $b=1,\ldots,L-1$, in order, expose four-cycles of the two matchings at that level. A cycle varies bits $b,b+1$, fixing the rest. Expose the output level in pairs of the last matching. Use any fixed order within each level.

For each exposed group $Y$ with past $P$ let $V$ be the projection onto its coordinates of the vectors in $`\mathop{\mathrm{span}}_{\mathbb Q}B`$ vanishing on all past wires. Its dimension $d$ is the increase of projection rank at this step. Thus $\sum d=r$, and for each fixed past the possible $Y$ belong to one translate of $V$ by taking differences.

For a symmetric concave function $C$ on $[0,1]$ write $C(U\mid P)$ for the average of $C$ on the probabilities of a sign $U$ being positive given $P$. Call it the credit of $U$ given $P$. It decreases under further conditioning by concavity.

At each group add the credits of the incoming gate products in the order in which they were produced on the preceding level, conditioning each on the earlier incoming products of this group. Subtract the credits of the outgoing products, each conditioned on $P$. Use no incoming terms at level zero and no outgoing terms at the last level.

The sum of all added credits dominates the sum of subtracted credits. Indeed the two incoming products $p,q$ at an internal group came from distinct groups. For the first internal level these were different input pairs. Later the preceding cycles vary bits $b-1,b$ and fix bit $b+1$, where the incoming gates differ. Thus for the pasts $`P_p,P_q`$ at the earlier exposures, $`P_q`$ already determines $p$ and

~~~math
                   C(p\mid P_p)+C(q\mid P_q)
                             \le C(p)+C(q\mid p).                    \tag{3}
~~~

For an output pair this follows just from $`C(p\mid P_p)\le C(p)`$.

## A credit for the sharp bound

In the proof of (1) measure entropy in bits, denoted by $H$. Put

~~~math
   A=a/\ln2,\quad c=(1-A)/2,\quad \lambda=1-c,\qquad
               C(v)=\min(\lambda v,\lambda(1-v),c).
~~~

For binary entropy $`h_2`$ in bits we have

~~~math
                          h_2(v)-2C(v)\le A .                        \tag{4}
~~~

Indeed $`h_2(v)-2\lambda v\le\log_2(1+2^{-1-A})\le A`$ by maximizing in $v$ and using $2^A\ge(1+\sqrt3)/2$. Use symmetry and $`h_2\le1`$ for the other terms of the minimum. Also $c\le A$.

Call each possible pair $(p,q)$ a cell. The incoming credit $C(p)+C(q\mid p)$ is at most $2c$. We use two additional bounds.

* For a single cell the sum is at most the probability of missing that cell. The first credit costs at most $\lambda$ times the probability of a wrong first sign. On that event the second credit costs at most $c$ conditionally, and $\lambda+c=1$. When the first sign is correct, the second costs at most the conditional probability of a wrong second sign.
* For two cells the sum is at most $c$ plus the probability of missing both. If the two first signs agree, predict that sign and pay at most $c$ on the second. Otherwise predict the second from the first and pay at most $c$ on the first.

### A four-cycle

Arrange the signs so that

~~~math
              Y=(x,px,y,qy),\qquad R=xy,\qquad S=pqR
~~~

where $R,S$ are the outgoing products. Given $P$ the incoming products are fixed, so the outgoing credits agree. Use the four basis vectors $`u_p=(1,p,0,0)`$ and $`v_q=(0,0,1,q)`$ for the two choices of each sign. At fixed past the possible points lie among $`xu_p+yv_q`$. Call $`u_p,v_q`$ the two axes of the cell, and $`u_p\pm v_q`$ its diagonals.

The entropy of $Y$ at this past minus the two outgoing credits is bounded as follows.

| Vectors in $V$ for the given cell | Bound in bits |
| --- | ---: |
| Both axes | $1+A$ |
| Neither axis and a diagonal | $1$ |
| Just one axis | $A$ |
| Neither axis and no diagonal | $0$ |

Indeed with both axes there are at most two choices given $R$, so use (4). With neither axis two distinct options must differ in both signs, requiring a diagonal. With just one axis no diagonal can occur, and $R$ determines the point, giving (4) alone.

Call a cell full if both axes occur, and diagonal if no axis but a diagonal occurs. We claim

~~~math
 H(Y\mid P)+C(p)+C(q\mid p)-C(R\mid P)-C(S\mid P)
                                \le 1-A+Ad.                           \tag{5}
~~~

* At $d=0$ only the incoming credits remain, at most $2c=1-A$.
* At $d=1$ a single axis gives at most $A+2c=1$. Without an axis there is at most one diagonal cell since diagonals in distinct cells are not proportional. Use the single-cell bound to get at most one.
* At $d=2$ a full cell determines $V$. Outside it the table gives at most $A$, so the single-cell bound gives at most $1+A$. Without a full cell, two axes on the same side give at most $A+2c$. With exactly one axis at most one cell is diagonal, since two diagonals in the remaining two cells and the given axis are independent. Pay at most $A$ outside that cell and use the single-cell bound to get at most $1+A$. With no axes at most two cells are diagonal. Indeed any three distinct cells give a tree on the four axes, so three corresponding diagonal vectors are independent by eliminating leaves. Now the two-cell bound gives at most $1+c\le1+A$.
* At $d=3$ with no full cell we have at most $1+2c\le1+2A$. Otherwise there are at most two cells that are full or diagonal. In fact a full cell uses two axes, leaving only the opposite cell eligible to be diagonal. A third axis gives two full cells and no diagonal cell. Outside the indicated cells the bound is $A$, so the two-cell estimate gives at most $1+A+c\le1+2A$.
* At $d=4$ the total is at most $1+A+2c\le1+3A$.

### The two outer levels

For an input pair with product $p$, its conditional entropy minus $C(p\mid P)$ and $Ad$ is at most $3(1-A)/2$. For $d\le1$ use at most $2^d$ choices in a translate of $V$, by projection onto $d$ independent coordinates. For $d=2$ the conditional entropy is at most $1+H(p\mid P)$. Apply (4) to get a bound $1+A+c-2A=3(1-A)/2$.

For an output pair with known incoming product $p$, its conditional entropy plus $C(p)$ minus $Ad$ is at most $1-A$. At $d=0$ use $C(p)\le c$. At $d=2$ use $1+c-2A\le1-A$. At $d=1$ the only direction allowing both choices for a given product is the line of $(1,p)$. Thus the entropy is bounded by the probability of one fixed product, and its credit is at most the probability of missing that product.

The chain rule and (3)–(5) give

~~~math
    H(X)-A r\le (1-A)
       \left(\frac{(L-1)w}{4}+\frac{3w}{4}+\frac{w}{2}\right),
~~~

proving (1) after conversion to nats.

### A family with independent cycle signs

Require both signs in each gate input pair to agree, and likewise in each output pair. Every gate product is one. Each internal four-cycle carries one free common sign, and each of the two outer levels carries $w/2$ free signs. All choices are independent. The indicators of these disjoint groups span precisely the span of the resulting configurations, by taking differences. Thus $r=w+(L-1)w/4$ and $`|B|=2^r`$. Together with (1) this gives (2).

## A bound retaining each local rank

Use nats again. Fix $1/4\le\beta\le1/3$, put $z=2^{1/\beta}$ and set

~~~math
  (W_0,W_1,W_2,W_3,W_4)
    =\left(4,\ z+3,\ \frac{z^2}4+\frac z2+1,
                      \ \frac{z^2}2+\frac z2,\ z^2\right).
~~~

Writing $`d_C`$ for the rank increment at each internal cycle $C$, we have

~~~math
    \boxed{\displaystyle
       \sum_C d_C\le r,\qquad
       \mathsf H(X)\le\frac{3w}{2}\ln2+
                                  \beta\sum_C\ln W_{d_C}.}           \tag{6}
~~~

Indeed choose the credit function to be $\beta$ times binary entropy in nats. The same four-cycle table holds in bits with $A$ replaced by $1-2\beta$. Thus in nats the table values have the form $`\beta\ln w_{pq}`$ with cell weights $z^2/4,z,z/4,1$ in the displayed order. The incoming credit is $\beta\mathsf H(p,q)$, so by nonnegative divergence from the normalized weights the local bound including all credits is $`\beta\ln\sum w_{pq}`$.

The dimension cases above give $`\sum w_{pq}\le W_d`$, using $8\le z\le16$. In dimensions zero and four all four weights agree. At dimension one compare $z/2+2$ with $z+3$. At dimension two a full cell gives $z^2/4+z/2+1$, while without one the sum is at most $\max(z,3z/2+1,2z+2)$. At dimension three two full cells give $z^2/2+z/2$, exactly one gives at most $z^2/4+3z/2$, and none gives at most $4z$.

Each input pair costs at most $(2-\beta)\ln2$ after subtracting its outgoing credit. Each output pair costs at most $(1+\beta)\ln2$ after adding the incoming credit. Summation proves (6).
