# A finite degree cutoff from a nonlinear differential equation

A polynomial identity involving a degree generating function, its derivatives and finitely many substitutions of the form $z\mapsto cz^b$ with positive rational $c$ suffices to prove a uniform Gram determinant margin. For an identity with a specified nonzero first derivative along the series, the proof gives a stopping algorithm. It extends the earlier criterion using linear recurrences. The existence of such an identity for the full degree list is open. [Linear recurrence criterion](when-a-degree-generating-function-certifies-a-finite-cutoff.md) · [Exact degree lists and determinant bounds](what-is-finite-in-the-determinant-gap.md)

## The degree series

At even degree $d\ge8$, use all monic irreducible reciprocal polynomials over $\mathbb Z$ with coefficients of magnitude at most $2^{d+1}$ and no root-of-unity quotient of two distinct roots. Let $R_k(P)=\Delta_k(P)/\Delta_{k-1}(P)$, where $\Delta_k(P)$ is the Gram determinant of $P,XP,\dots,X^{k-1}P$ for the coefficient inner product and $\Delta_0(P)=1$. Define

~~~math
 C_d=\max_{P}\left\lceil\frac{1}{R_{d^2}(P)-1}\right\rceil,
 \qquad B_j=\max_{4\le i\le j}C_{2i},
 \qquad L_j=\lfloor\log_2(1+B_j)\rfloor .
~~~

Set each empty maximum to zero. These integers are computable because each degree list is finite and every ratio is rational and strictly greater than one. Put $e_j=1$ if $L_j>L_{j-1}$ and $e_j=0$ otherwise, for $j\ge1$. Define $F(z)=\sum_{j\ge1}e_jz^j$. The effective degree bound above gives $B_j\le\lceil16(\ln(2j))^3\rceil$ for $j\ge4$. Thus

~~~math
 \#\{j\le N:e_j=1\}\le L_N
 \le\left\lfloor\log_2(1+\lceil16(\ln(2N))^3\rceil)\right\rfloor .
~~~

If $F$ has no term beyond $N$, then $L_j\le L_N$ and $B_j\le 2^{L_N+1}-2$ for all $j$. A common margin in $R_{d^2}(P)\ge1+\epsilon$ is $\epsilon=1/\max(1,2^{L_N+1}-2)$.

## A polynomial or algebraically independent series

Let $`\theta=z\,d/dz`$. Either $F$ is a polynomial or the series indexed by the distinct triples in

~~~math
          \theta^i(F(cz^b)),\qquad i\ge0,\quad b\ge1,\quad c\in\mathbb Q_{>0}
~~~

are algebraically independent over $\mathbb Q(z)$, where $i,b$ are integers. In particular, a single nonlinear algebraic differential equation for $F$ implies finite support. An identity involving substitutions such as $F(2z)$ or $F(z^2)$ works as well.

Clear denominators in a proposed relation to obtain a nonzero polynomial $Q$ in $z$ and indeterminates $Y_{b,c,i}$. Substituting the corresponding series gives zero. Let $b_0$ and $b_1$ be the smallest and largest powers $b$ appearing, $h=\deg_zQ$, and $D$ the total degree in the $Y$ variables. Write $A_{b,c,i}(z)$ for the partial derivative with respect to $Y_{b,c,i}$ evaluated at the actual series. Suppose at least one such partial for $b=b_0$ is nonzero. A relation of least total degree in the $Y$ variables has this property, if any relation exists. In characteristic zero, the partial derivative with respect to each occurring variable is a nonzero polynomial of smaller total degree. Its evaluation cannot then vanish.

Let $v$ be the minimum order of vanishing among the nonzero partials with $b=b_0$. Form the integer-indexed exponential sum

~~~math
   I_c(m)=\sum_i[z^v]A_{b_0,c,i}(z)\,(b_0m)^i,\qquad
   J(m)=\sum_c c^m I_c(m).
~~~

At least one $I_c$ is a nonzero polynomial since the powers of $m$ within each $I_c$ are distinct. There is a computable $N_0\ge\max(4,v)$ beyond which $J(m)$ is nonzero. Choose the largest $C$ with $I_C\ne0$, and let $u$ be the absolute value of its leading coefficient. For all sufficiently large $m$ we have $|I_C(m)|\ge u/2$. An explicit threshold is the greater of one and twice the sum of the absolute values of its lower coefficients divided by $u$. Start $N_0$ above this threshold. If there are smaller $c$ with $I_c\ne0$, let $\lambda$ be the largest $c/C$ among them, $H$ the sum of their absolute coefficient sums and $s$ the largest of their degrees. Increase $N_0$ until

~~~math
   H N_0^s\lambda^{N_0}\lt u/2,\qquad
   \lambda(1+1/N_0)^s<1.
~~~

Both tests use rational arithmetic. The second makes the first bound decrease thereafter, so all smaller scales combined have magnitude below that of the term at $C$. If there are no smaller scales, the threshold for $I_C$ alone suffices. Positivity and distinctness of the scales at each fixed $b$ are used here.

For $N\ge N_0$ truncate $F$ through degree $N$ to form $S$. If $F\ne S$, let $m>N$ be the first omitted exponent with a nonzero coefficient. Substituting $S$ in place of $F$ in $Q$ gives a polynomial of degree at most $h+D b_1 N$. Its order at zero is exactly $b_0m+v$. Indeed the coefficient from terms of first order at that index is $-J(m)$. Every partial at $b_0$ has order at least $v$, so later omitted exponents contribute only in higher degrees. Terms of first order from larger $b$ have order at least $(b_0+1)m$. All terms of second or higher order in the differences have order at least $2b_0m$. Both bounds exceed $b_0m+v$ because $m>v$. Consequently any next exponent satisfies

~~~math
                   b_0m+v\le h+D b_1N .
~~~

## How to stop the calculation

From a proved identity with the stated nonzero partial, compute the finite coefficients of the substituted partial derivatives until the first nonzero coefficient at the smallest power $b_0$ is reached. This supplies $v$, the $I_c$ and hence $N_0$. Starting there, compute the degree list through the successive indices $N_{t+1}=h+D b_1N_t+1$. Stop as soon as $(N_t,N_{t+1}]$ contains no term of $F$. The preceding inequality proves that the last term lies at or before $N_t$. The formula for $\epsilon$ then needs only the degree computations already made.

Termination follows from the explicit sparsity estimate. If every one of the first $t$ intervals contained a term, there would be at least $t$ terms through $N_t$. But $N_t\le(N_0+h+1)(D b_1+h+2)^t$, so the displayed bound on that count is $O(\log(t+2))$. One can also calculate a search limit in advance by taking the first $t$ with $t>\lfloor\log_2(1+\lceil16(\ln(2N_t))^3\rceil)\rfloor$. This proves the dichotomy and gives a finite calculation for a certified identity with the indicated nonvanishing. A singular identity can still prove the qualitative conclusion by the least-degree argument. Applying this particular stopping rule requires a relation with a detectable partial at $b_0$.

For a calculation with two scales, take $S=z+z^2$, $U=S(2z)$ and $V=S(3z)$. They satisfy $U\theta V-V\theta U-6z^3=0$. The substituted partials at the two scales have $v=1$. Their first-difference coefficient is given by

~~~math
 J(m)=2^m(3-3m)+3^m(-2+2m)=(m-1)(2\cdot3^m-3\cdot2^m),
~~~

which is positive for $m\ge2$. Any other solution agreeing with $z+z^2$ through degree two would give a first difference at degree $m\ge3$. Its substituted equation would then differ at degree $m+1$, contradicting the identity.

Singularity can genuinely hide the last index. For $G=F-z^8$ consider $G\theta^2G-(\theta G)^2=0$. The series $F=z^8$ and $F=z^8+z^m$ for every $m>8$ all satisfy the equation. They obey the sparse support bound, and $m$ can exceed any prescribed prefix length. At $F=z^8$ every substituted partial derivative vanishes identically. Thus this supplied equation and any initial segment agreeing with $z^8$ permit arbitrarily late last terms. A separately established regular relation, or other arithmetic information about the particular sequence, can distinguish the branches.
