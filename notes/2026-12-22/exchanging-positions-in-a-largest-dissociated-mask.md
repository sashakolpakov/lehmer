# Exchanging positions in a largest dissociated mask

A set of positions is dissociated when all its binary sums are distinct. Equivalently it has no nonzero relation with coefficients $0,\pm1$. We show that requiring the **largest** dissociated masks to keep their sums distinct for one more digit forces a totally unimodular representation of the independence system. For a first drop on consecutive powers this has consequences for many strides at once.

## The exchange theorem

Take a finite list of weights in an abelian group with no elements of order two or three, and write $r>0$ for the maximum size of a dissociated subset of the positions. Call a dissociated set of size $r$ a maximum. Assume

~~~math
       \text{on every maximum, all sums with digits }0,1,2
                           \text{ are distinct}.                    \tag{1}
~~~

This says exactly that a relation with coefficients of absolute value at most two on a maximum must be zero.

**Theorem.** Fix any maximum $M$. Every weight has a unique expression on $M$ with coefficients $0,\pm1$. Put these expressions into columns, in the coordinates of $M$. The resulting integer matrix is totally unimodular, meaning that every square minor is $0,1$ or $-1$. Its rationally independent sets are exactly the dissociated masks. For any other maximum the expression matrix changes by the ordinary integral change of basis.

Thus a failure of this representation certifies a maximum on which two ternary words agree. This conclusion concerns the actual weights. The representation identifies which masks are dissociated. We do not assume that it captures every equality between individual words on a dependent mask.

### One extra position

Existence of each expression follows by maximality, and uniqueness by subtracting expressions and using (1). Positions of $M$ are their own coordinate vectors.

On any list of $r+1$ positions containing a maximum there is exactly one nonzero signed relation up to sign. Indeed the one extra weight must occur in it, and has a unique signed expression on the maximum. Call this relation the circuit. Deleting any position in its support leaves a maximum, since there is no other signed relation. In particular

~~~math
       \boxed{\displaystyle
       \text{every nonzero relation of height at most two on the list}
       \text{ contains the circuit support}.}                        \tag{2}
~~~

Here height means maximum absolute coefficient. Otherwise deleting a missing circuit position contradicts (1).

### Two outside positions cannot disagree on orientation

Take two positions outside $M$, with weights $x,y$. We also use $x,y$ as formal position symbols in relations. Orient the weights of $M$ individually by signs. This preserves (1) and dissociation. Suppose the expressions disagree in relative sign across their common support. Then we can write

~~~math
                    x=A+H+K,\qquad y=B+H-K,
~~~

where $A,B,H,K$ are sums on disjoint subsets of the oriented $M$. The first two use exclusive positions and may be empty. The last two are both nonempty. Each named sum also denotes the formal sum of its positions.

Fix $k$ in $K$ and consider the list $`J=(M\setminus\{k\})\cup\{x,y\}`$. It contains a maximum by exchanging $k$ for $x$. On $J$ there is a relation

~~~math
                       R=x+y-A-B-2H .
~~~

Let $C$ be the circuit of $J$, normalized to have coefficient one at $x$. Both $x$ and $y$ must occur, since replacing $k$ by either gives a maximum. By (2) the circuit contains only positions of $R$.

Every position of $A$ occurs in $C$. Otherwise, for a missing position $a$ in $A$, the list $`(M\setminus\{a\})\cup\{x,y\}`$ would contain both $C$ and $y-B-H+K$, two distinct signed relations up to sign. It contains a maximum by exchanging $a$ for $x$, a contradiction. The same reasoning works for $B$.

Every position of $H$ that occurs in $C$ has coefficient **positive**. If some $h$ in $H$ had coefficient $-1$, subtract $x-A-H-K$ from $C$. This gives a nonzero relation of height at most two missing $x$ and $h$, hence supported on the maximum $`(M\setminus\{h\})\cup\{y\}`$. This contradicts (1).

It follows that $R+C$ is a nonzero relation of height at most two. Equation (2) prevents cancellation at any position of $C$. Thus on $x,y,A,B$ the signs of $C$ coincide with those of $R$. On $H$ write $H'$ for the subsum of the positions used by $C$. Subtracting the relations gives

~~~math
                              2H+H'=0 .                              \tag{3}
~~~

If $C$ misses a position $h$ of $H$, it is also the circuit on $`(M\setminus\{h\})\cup\{x,y\}`$. Apply (2) there to $x-y-A+B-2K$. This forces $H'$ empty. Thus $H'$ is either empty or all of $H$. Now (3) gives $2H=0$ or $3H=0$. Both are impossible by the hypotheses on the group and dissociation of $M$.

### From the exchange to all minors

Write $u,v$ for the expression columns of $x,y$ in $M$. If $`u_i\ne0`$, replacing $i$ by $x$ gives a maximum. In this new basis the ordinary expression for $y$ has coefficient $`v_i/u_i`$ at $x$ and the coefficients

~~~math
                       v_j-(v_i/u_i)u_j\qquad(j\ne i)
~~~

elsewhere. These are signed digits by the orientation just proved. The displaced position $i$ also has a signed expression by solving for it directly. Thus uniqueness identifies the entire new matrix with the result of this pivot.

Start with the original coordinate matrix. Any rational column basis is reached by such pivots. Indeed a column of the desired basis outside the current one has a nonzero coefficient at some position outside the desired basis, by independence. Exchange there. Every pivot has determinant of absolute value one, so all full minors are zero or have absolute value one. A nonzero smaller minor extends to a full one by adjoining the unused coordinate directions, present as columns of $M$. This proves total unimodularity.

Every rationally independent set extends to a column basis and is therefore dissociated. For the converse take a minimally dependent subset, extend all but one of its positions to a basis, and express the remaining column in that basis. The expression uses only the chosen subset and has signed coefficients by the pivot result. Evaluating at the original weights gives a signed relation. This also proves that every maximum is a column basis.

## At the first drop on powers

Use the [first drop for the dissociated dimension](a-theta-series-from-square-numbers-of-rows-in-one-prime-cycle.md#finite-coefficients). Fix an integer $L\ge2$. Write $`d_j(\alpha)`$ for the largest dissociated size on the first $j$ powers starting at one. Suppose $t+1$ is the first length at which $`L d_{t+1}(\alpha)<t+1`$ for some nontorsion algebraic unit. Fix a witness $\alpha$ and put $`r=d_{t+1}(\alpha)`$. Then

~~~math
                   t=Lr,\qquad
                   d_j(\alpha)=r\quad(t-L+1\le j\le t+1).            \tag{4}
~~~

Indeed $`t\le Ld_t(\alpha)\le Lr<t+1`$, and $`d_{t-L+1}(\alpha)\ge\lceil(t-L+1)/L\rceil=r`$.

Choose any maximum $M$ inside $[0,t-L]$. Every translate $M+s$ for $0\le s\le L$ is again a maximum in $[0,t]$. Thus every power with exponent in $[-L,t]$ has a signed expression on $M$, by expressing a power on a translate and dividing by the shift.

Suppose (1) holds on $[0,t]$. Apply the exchange theorem and write $`v_i`$ for the expression columns on $M$. There is a unimodular integer matrix $S$ with

~~~math
                 v_i=S^i v_0\qquad(0\le i\le t).
~~~

Indeed take the change sending the basis indexed by $M$ to the one indexed by $M+1$, matching the positions by translation. For $`i<t`$ the expression for $\alpha^i$ on $M$ translates to a signed expression for $\alpha^{i+1}$ on $M+1$. By uniqueness and the exchange theorem this is the expression of $`v_{i+1}`$ in that basis, proving the shift rule.

The first $r$ columns are independent, since an earlier dependence would propagate to the whole list. They form an integral basis. The monic recurrence $F$ of $S$ on $`v_0`$ has degree $r$, signed coefficients and constant term $\pm1$. In particular $F(\alpha)=0$ by evaluating the first relation. Thus the representation is the cyclic algebra $\mathbb Q[X]/(F)$, with multiplication by $X$ inducing $S$. The degree $r$ can exceed that of $\alpha$.

## Rank loss at every odd prime in range

For $q\ge1$ let $`F_q`$ be the minimal polynomial of $S^q$ on the cyclic vector $`v_0`$, and $`r_q`$ its degree. Thus $`F_1=F`$, $`r_1=r`$. Whenever $`q r_q\le t`$, the first $`r_q`$ columns of the stride $q$ are independent, and the next is a signed combination of them by extending to a column basis. In particular $`F_q`$ has signed coefficients. The constant term is nonzero by invertibility. The stride list through $t$ has rank $`r_q`$, hence has largest dissociated size $`r_q`$ at $\alpha^q$.

For each odd prime $p$ we claim

~~~math
     \boxed{\displaystyle
          p q r_q\le t\quad\Longrightarrow\quad
                   r_q-r_{pq}\ge p-2 .}                             \tag{5}
~~~

The congruence here is related to the [cubing obstruction](../2026-12-11/cubing-bounds-the-length-of-a-totally-unimodular-model-of-irreducible-powers.md). We keep the loss in the rank when the stride actually does identify roots.

Write $`F_q=\sum_{i=0}^{r_q} a_i X^i`$. Consider the vector

~~~math
             z=F_q(S^{pq})v_0=\sum_{i=0}^{r_q}a_i v_{pqi}.
~~~

It is divisible by $p$ in the ambient integer lattice, by $`F_q(X^p)\equiv F_q(X)^p\bmod p`$ and $`F_q(S^q)v_0=0`$. It is nonzero. Otherwise $`F_q(X)`$ divides $`F_q(X^p)`$ by the definition of the cyclic recurrence. Its nonzero roots would be closed under raising to the power $p$, forcing them all to be roots of unity. But $`F_q`$ contains the root $\alpha^q$, by evaluating its signed relation.

Complete the first $`r_{pq}`$ columns at stride $pq$ to a column basis. In its integral coordinates the first $`r_{pq}`$ terms in $z$ contribute at most one in absolute value to any coordinate. The remaining $`r_q+1-r_{pq}`$ terms also contribute at most one each. A nonzero coordinate has absolute value at least $p$, which proves (5).

In particular (1) forces every odd prime $p\le L$ to occur as the order of a quotient of distinct roots of $F$, even if there is no such quotient among the conjugates of $\alpha$. More precisely, if $p^j\le L$, then some quotient of roots of $F$ has exact order $p^j$. Apply (5) with $q=p^{j-1}$. To verify the implication, the recurrence $`F_q`$ is the least monic polynomial $G$ such that $F(X)\mid G(X^q)$. Thus its roots are the $`q`$th powers of the roots of $F$, and the multiplicity at an image is the largest source multiplicity there, since the roots are nonzero. A strict rank drop from $q$ to $pq$ requires two distinct $`q`$th powers with the same $`p`$th power.

There is also a test on the reduction of $F$ alone. Factor $`\overline F=\prod_f f^{m_f}`$ over $`\mathbb F_p`$, for distinct monic irreducibles $f$. For $p^j\le L$ one has

~~~math
                   r_{p^j}=\sum_f(\deg f)\left\lceil
                                             \frac{m_f}{p^j}\right\rceil .
~~~

Indeed the stride columns through the first dependence have unchanged rank modulo $p$ by total unimodularity. The reduction in the first consecutive basis is the cyclic algebra modulo $\overline F$. Its stride recurrence is the least monic $G$ with $\overline F\mid G(X^{p^j})=G(X)^{p^j}$, proving the formula. Thus for odd $p$ some $`m_f`$ must exceed $p^{j-1}$. For powers of two the [doubling obstruction](../2026-12-17/how-doubling-the-exponents-constrains-totally-unimodular-models-of-prime-powers.md#comparing-the-signs-before-and-after-doubling) gives a strict drop whenever $`4\cdot 2^{j-1}r_{2^{j-1}}\le t`$. Indeed equality of those two ranks would make the binary stride recurrence squarefree, and the cited rational assertion would force all its roots to be torsion.

The [regular matroid bound](linear-rank-when-the-dissociated-subsets-of-powers-form-a-regular-matroid.md#the-growth-theorem) now excludes the entire shifted model at a first failure with $L\ge8$. Thus a maximum must have a collision for digits $0,1,2$. Whether such first failures exist for arbitrarily large $L$ remains open.
