# Coherent recurrences and local multiplicities along a chain

## A common terminal factor

Let $p$ be an $n$-bit prime, $`x\in\mathbb F_p^\times`$, $1\le N\le n$, $q\ge2$ an integer and $`y_i=x^{q^i}`$ for $0\le i\le k$. Suppose

~~~math
       S_N(y_i)=\ln\left|\sum_{j=0}^{N-1}\{0,y_i^j\}\right|
              \le\delta N\quad(0\le i\le k),\qquad q\delta\le c ,
~~~

where $c>0$ is a sufficiently small absolute constant. Take monic integral recurrences $`G_i`$ as in [the single count estimate (7)](ordinary-growth-at-a-subpolynomial-stride.md#at-one-small-count-with-no-order-hypothesis). No order hypothesis is needed.

For $`z\in\mathbb F_p`$ put $`\mathfrak m_z=(p,T-\widetilde z)`$ in $\mathbb Z[T]$, with any integer representative. For $F\ne0$ write $`\nu_z(F)`$ for the largest $h$ with $`F\in\mathfrak m_z^h`$. Put $`m_i=\nu_{y_i}(G_i)\ge1`$. For a monic $B$, write $B^{(q)}$ for the monic polynomial on the $`q`$th powers of its roots, using the **maximum** multiplicity when powers coincide. This is integral for integral $B$ by Galois invariance.

**Theorem.** Take any positive integers $`u_i`$ and put

~~~math
 \begin{aligned}
     B_i&=G_i^{u_i},\qquad M=\min_{0\le i\le k}u_i m_i,\qquad
                      \eta=\frac{\delta N}{n},
      \\ C_0&=B_0,\qquad C_i=\gcd(B_i,C_{i-1}^{(q)})\quad(1\le i\le k).
 \end{aligned}
~~~

Then with an absolute constant

~~~math
       \boxed{\displaystyle
         (M-\nu_{y_k}(C_k))_+^2\ll\eta\sum_{i=0}^k u_i^2.}           \tag{1}
~~~

Here $`t_+=\max(t,0)`$. The estimate works on every consecutive subinterval with the recursion restarted there.

In particular $`C_k(y_k)=0\bmod p`$ if

~~~math
       \boxed{\displaystyle
             \eta\sum_{i=0}^k m_i^{-2}\le c .}                       \tag{2}
~~~

Indeed choose $M$ a common multiple of the $`m_i`$ and $`u_i=M/m_i`$. The root sets of the $`C_i`$ are independent of the positive powers used. The simpler condition $(k+1)\delta N\le cn$ suffices by taking every $`u_i=1`$.

Thus under (2) there is an algebraic unit $\alpha$ with $`G_i(\alpha^{q^i})=0`$ for every $i$, such that the minimal polynomial of $\beta=\alpha^{q^k}$ vanishes at $`y_k`$ modulo $p$. Choose a factor of $`C_k`$ vanishing there and follow a root backwards through the recursion. If $`y_k`$ has order at least $N$, this gives a nontorsion $\beta$ by the single count estimate. The assertion marks the **terminal** root. A preimage need not reduce to the originally chosen residue.

## Comparing all the recurrences in one matrix

Write $`f_B(v)`$ for the log Euclidean covolume of the first $v$ coefficient shifts of $B$, with $`f_B(0)=0`$. With $L=\lfloor N/2\rfloor$ and $`d_i=\deg G_i`$, the single count estimate gives

~~~math
                 1\le d_i\ll\delta N,\qquad f_{G_i}(L)\ll\delta N .
~~~

Indeed $`f_{G_i}(N-d_i)=h_N(G_i)`$ in that estimate, $`d_i\le N/2`$, and $`f_{G_i}`$ is nondecreasing by orthogonalization and the unit leading coefficient. We have $N$ large and $`q<p`$ since $\ln2\le\delta N$.

Let $`r_i=u_i d_i`$, put $`r_{-1}=r_{k+1}=0`$, and use widths

~~~math
        w_i=q(r_{i-1}+2r_i+r_{i+1}).
~~~

Let $`Y_i`$ have columns the remainders of $`1,T,\ldots,T^{w_i-1}`$ modulo $`B_i`$ in the power basis. Its rows are a basis of the integral recurrence lattice since the first $`r_i`$ columns are the identity. Their log volume is $`f_{B_i}(w_i-r_i)`$ by [complementary minors (3)](ordinary-growth-at-a-subpolynomial-stride.md#recurrence-volumes-and-a-common-root).

The [Toeplitz power inequality (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) gives

~~~math
           f_{B_i}(u_iL)\le u_i^2(f_{G_i}(L)+d_i/2)
                                      \ll u_i^2\delta N .
~~~

Log volumes are subadditive in the number of shifts by splitting into blocks and orthogonally projecting. Thus $`f_{B_i}(w_i-r_i)`$ is at most $`1+w_i/(u_i L)`$ times this last bound. Since $`q d_i\ll N`$, summation and $`2u_i u_j\le u_i^2+u_j^2`$ give

~~~math
               \sum_i(f_{B_i}(w_i-r_i)+r_i)
                         \ll\delta N\sum_i u_i^2 .                   \tag{3}
~~~

Take the direct sum of the free abelian groups $`\mathbb Z[T]/(B_i)`$ in these bases. Form its additive quotient $\mathcal A$ by identifying $T^{qj}$ at $i$ with $T^j$ at $i+1$ for $`0\le i<k`$ and $`0\le j<r_i+r_{i+1}`$. These identifications then hold for all $j\ge0$. Indeed the sequence of relation vectors on each edge comes from iterating multiplication by $T^q$ and $T$ on the respective summands. Apply Cayley–Hamilton in dimension $`r_i+r_{i+1}`$.

The matrix of the defining columns is $YD$, with $Y$ the block diagonal matrix of the $`Y_i`$ and $D$ having one $+1$ and one $-1$ per column at the indicated positions. The widths ensure all positions fit. Its operator factor satisfies $`\|D\|\le2`$ since each row is used at most twice. Select a maximal independent list of relation columns and complete with coordinate columns in the direct sum to a square nonsingular matrix. The latter columns are also available from $Y$. The absolute determinant dominates $`|\mathcal A_{\rm tors}|`$ by the determinantal divisor formula, expanding along the added columns. The completed matrix is $Y$ times a matrix of operator norm at most $\sqrt5$, since the extra coordinate columns before multiplying by $Y$ are orthonormal. Bounding the volume of the rows and using (3) gives

~~~math
                  \ln|\mathcal A_{\rm tors}|
                            \ll\delta N\sum_i u_i^2 .                \tag{4}
~~~

## The terminal summand and the local quotient

Over $\mathbb Q$, a linear functional on $\mathcal A$ is a family of recurrence sequences, one per vertex, with the next sequence obtained by keeping every $`q`$th entry starting at zero. The entries are the functional's values on successive monomials. At vertex $i$ the sequence satisfies $`C_i`$. Indeed sampling a recurrence for $`C_{i-1}`$ gives one for $`C_{i-1}^{(q)}`$ by sampling the basis sequences $j^a z^j$ at each root $z$, with $a$ below its multiplicity. The sequence also satisfies $`B_i`$, so Bézout gives the gcd recurrence. Thus every multiple of $`C_k`$ in the terminal summand maps to torsion in $\mathcal A$, since every rational functional kills it.

Use the finite ring $`R=\mathbb Z[T]/\mathfrak m_{y_k}^M`$. Starting with $`z_k=T`$ in $R$, choose $`z_i`$ reducing to $`y_i`$ with $`z_i^q=z_{i+1}`$ successively backwards. These exist by lifting one power of the maximal ideal at a time, since the derivative $`q y_i^{q-1}`$ is nonzero in the residue field. Each $`B_i(z_i)=0`$ because $`B_i`$ has depth at least $M$ at $`y_i`$. Hence evaluation at $`z_i`$ gives an additive map from $\mathcal A$ to $R$ respecting the identifications.

Write $`h=\nu_{y_k}(C_k)`$. If $`h<M`$, the image of the torsion subgroup contains the ideal generated by $`C_k`$ in $R$. Its size is

~~~math
              |\mathbb Z[T]/\mathfrak m_{y_k}^{M-h}|
                                  =p^{(M-h)(M-h+1)/2}.
~~~

In fact [joint depth](a-common-divisor-at-nearly-the-full-joint-depth.md#a-test-on-signed-subsets) is additive under multiplication because the lowest homogeneous parts in the two symbols for $`p,T-\widetilde y_k`$ multiply in a polynomial ring over $`\mathbb F_p`$. The size follows by taking Taylor coefficients of orders $0,\ldots,M-h-1$ modulo $p^{M-h},\ldots,p$ respectively. Comparison with (4) proves (1).

## Two logarithms when powering keeps the marked roots distinct

Call a complex root of $`G_i`$ marked when its minimal polynomial vanishes at $`y_i`$ modulo $p$. Suppose in addition that for each $`i<k`$, whenever $z$ is a marked root of $`G_i`$ and $w$ is any root of $`G_i`$ with $w^q=z^q$, one has $w=z$. Then the common unit conclusion holds under the weaker length condition

~~~math
            \boxed{\displaystyle
              (k+1)\eta\le c(\ln(1/\eta))^2,}                       \tag{5}
~~~

and one can require that the minimal polynomial of $\alpha$ itself vanish at $x$ modulo $p$. The extra hypothesis is used only in this section.

One sufficient test is that $`y_i`$ be the only root of $`G_i`$ in $`\overline{\mathbb F}_p`$ with $`q`$th power $`y_{i+1}`$. Indeed one can reduce a marked $z$ to $`y_i`$ by extending the map on $\mathbb Z[z]$ to a reduction of the splitting field at a prime over its kernel. A distinct $w$ as above would have $w/z$ a nontrivial $`q`$th root of unity. It remains nontrivial on reduction since $p\nmid q$.

For $q=2$ it suffices that none of the $`G_i`$ for $`i<k`$ be even as a polynomial, provided they are obtained by the consecutive-width construction of (7). In fact, if $`G_i(-y_i)=0`$ modulo $p$, at the selected width the optimizer consisting of the fitting multiples of $`G_i`$ remains feasible after changing coefficient signs at every odd position. The sign change preserves both covolume and rank. Uniqueness of the greatest-rank minimizer makes the lattice invariant, so $`G_i(-T)`$ is a multiple of $`G_i(T)`$ of the same degree. They agree by their nonzero constant term.

### A probability vector at each vertex

For labels $P$ take all monic irreducible factors over $\mathbb Q$ of the $`G_i(T^{q^i})`$ that vanish at $x$ modulo $p$. They are integral by monicity. On this finite list put

~~~math
          v_i(P)=\frac{\nu_x(P)\,\mathrm{mult}_P(G_i(T^{q^i}))}{m_i}.
~~~

These are probability vectors with entries in $`m_i^{-1}\mathbb Z`$. Indeed $`\nu_z(F(T^r))=\nu_{z^r}(F)`$ when $z\ne0$ and $p\nmid r$, since with representatives $\widetilde z,\widetilde z^r$ the linear term of $T^r-\widetilde z^r$ is a unit modulo $p$ times $T-\widetilde z$.

For a consecutive interval $I=[a,b]$ put

~~~math
             g(I)=1-\sum_P\min_{i\in I}v_i(P).
~~~

We claim that

~~~math
                g(I)^2\ll\eta\sum_{i\in I}m_i^{-2}.                 \tag{6}
~~~

On $I$ take $M$ a common multiple of the $`m_i`$ and $`u_i=M/m_i`$ in (1).

We apply the matrix estimate (4) to **the initial summand** of the interval. The finite ring is now $`\mathbb Z[T]/\mathfrak m_{y_a}^M`$ and the evaluation on vertex $i$ sends the variable to $T^{q^{i-a}}$. As before, each $`B_i`$ vanishes under its evaluation and these evaluations respect all the identifications.

Set $`H=\gcd_{i\in I}B_i(T^{q^{i-a}})`$. For each rational functional on the quotient, expand its initial sequence in the basis $j^t z^j$ for $`B_a`$. At a marked root $z$ of $`B_a`$, let $t$ be the largest exponent with nonzero coefficient, if any. This term persists under sampling through the entire interval. Indeed the current root is marked at its current vertex by reduction from $z$. No other root contributing to the current sequence has the same $`q`$th power, by the hypothesis. Sampling multiplies its leading coefficient by $q^t\ne0$. Consequently every $`B_i`$ has $z^{q^{i-a}}$ with multiplicity at least $t+1$, and $H$ has $z$ with multiplicity at least $t+1$.

Let $U$ be the product of all unmarked irreducible factors of $`B_a`$ with their full multiplicities. The initial sequence thus satisfies the recurrence $U H$, since $U$ also accounts for every unmarked term. Every multiple of $UH$ on the initial summand maps to torsion. Its image generates the same ideal as $H$ in the finite ring because $`U(y_a)\ne0`$ modulo $p$.

Now $H(T^{q^a})$ is the gcd after substitution by Bézout over $\mathbb Q$. Its depth at $x$ is $M(1-g(I))$ by taking the minimum at every label. This equals the depth of $H$ at $`y_a`$. The same ideal size calculation used for (1), together with (4), gives (6).

### Gaps between fractions

For an integer $R\ge2$ list in increasing order all reduced fractions in $[0,1]$ with denominator at most $R$. For two entries $s,t$ let $`D_R(s,t)`$ be the sum of the squares of the consecutive gaps between them. This is a path metric and $`D_R(s,t)\le |s-t|^2`$. For each positive entry $z$,

~~~math
                      D_R(0,z)\gg z\,\frac{\ln R}{R^2}.              \tag{7}
~~~

If $z\le1/\ln R$ the first gap $1/R$ suffices. Otherwise, for $\sqrt R\le B\le R$ the number of positive reduced fractions at most $z$ with denominator at most $B$ is $\gg zB^2$ for large $R$. Indeed the number of pairs $1\le a\le bz$, $b\le B$ is $z B^2/2+O(B)$. Discard those with a common divisor $h\ge2$ at a cost of at most

~~~math
                 \frac{z B^2}2\sum_{h\ge2}h^{-2}+O(B\ln(2B)).
~~~

The sum is strictly below one and the error is $o(zB^2)$ uniformly. Each such reduced fraction $a/b$ has preceding gap at least $1/(bR)$. Summing $b^{-2}$ over the fractions up to denominator $R$ gives $\gg z\ln R$ by partial summation from $\sqrt R$, proving (7). Bounded $R$ can be included by reducing the absolute constant.

### Charging each denominator scale

Suppose no label is positive everywhere. Fix $2\le R\le\eta^{-1/5}$. We show

~~~math
              \eta\sum_{i:m_i>R}m_i^{-2}\gg\frac{\ln R}{R^2}.       \tag{8}
~~~

If all $`m_i>R`$, use (6) on the full interval, with $g=1$. Otherwise mark the vertices with $`m_i\le R`$ for this argument only. Form intervals between successive marked vertices, including both endpoints, and the two tails to the ends of the chain. Only the marked endpoints are shared. Start at any marked vertex $j$. For each label with $`v_j(P)>0`$ travel to a vertex where that coordinate is zero, which exists by assumption.

Along this route, for every fully traversed interval with marked endpoints $a,b$, charge $`D_R(v_a(P),v_b(P))`$. In the interval where the coordinate first vanishes, charge $`D_R(v_e(P),0)`$ from the entering marked endpoint $e$ instead. All arguments of $`D_R`$ are on the fraction list. By the triangle inequality and (7), the sum of the charges is at least

~~~math
                 \sum_P D_R(0,v_j(P))\gg(\ln R)/R^2.
~~~

On one interval $I$ the fully traversing charges total at most

~~~math
       \left(\sum_P|v_a(P)-v_b(P)|\right)^2\le4g(I)^2.
~~~

For the ending charges from either one endpoint, the sum of the entering coordinates that vanish in $I$ is at most $g(I)$ by definition. Thus the total charge on $I$ is at most $6g(I)^2$.

Each positively charged interval has $g(I)\ge R^{-2}$. Indeed distinct endpoint fractions differ by at least $R^{-2}$, and an entering positive coordinate that vanishes is at least $1/R$. In (6) the at most two marked vertices contribute $O(\eta)$, which can be absorbed into half of $g(I)^2$ since $\eta R^4\le\eta^{1/5}$ is sufficiently small. All other vertices have $`m_i>R`$ and belong to only one interval. This proves (8).

Multiply (8) by $R^2$ and sum over powers of two up to $\eta^{-1/5}$. Each vertex contributes $O(\eta)$ in total since $`\sum_{R<m_i} (R/m_i)^2`$ over these powers is bounded. The right side sums to $\gg(\ln(1/\eta))^2$. This contradicts (5) for sufficiently small $c$. Hence some label $P$ is positive at every vertex. Any root of $P$ gives the required $\alpha$.
