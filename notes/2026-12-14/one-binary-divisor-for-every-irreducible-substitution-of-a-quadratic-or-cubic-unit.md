# One binary divisor for every irreducible substitution of a quadratic or cubic unit

For a nontorsion algebraic unit with minimal polynomial $P$, let $S_n(P)$ count the subsets of the first $n$ powers to which one can assign signs so that their sum is zero. Include the empty subset and count each support once. For every such unit of degree two or three, at every length,
```math
                         S_n(P)\le 2^{41n/42}.                         \tag{1}
```
This gives a single divisibility test at each sufficiently large width $a$. On all $a$ sites use one monic irreducible $Q_a$ over $\mathbb F_2$ of degree $t=\lfloor42a/43\rfloor$. It can be chosen so that no nonzero signed polynomial of degree below $a$ whose support polynomial is divisible by $Q_a$ vanishes at **any** root of **any** irreducible $P(T^h)$ in this family, for every $h\ge1$. Each such root therefore has at least $2^{a-t}\ge2^{a/43}$ distinct ordinary subset sums. The same test works at every eligible prime input having one of these signed collision partitions. [Binary tests and transfer to prime inputs](two-binary-polynomial-divisibility-tests-at-each-original-width.md)

## Five finite automata give the bound at every length

If $P$ divides a nonzero signed polynomial, every root has absolute value strictly between $1/2$ and $2$. At modulus at least two, the leading term of a signed polynomial exceeds all earlier terms in absolute value combined. Removing the initial monomial and applying the argument to the reversal gives the lower limit. A unit outside this range has $S_n(P)=1$.

The remaining monic irreducibles reduce to the five rows below under replacing $T$ by $-T$ and taking monic reciprocals. Substitution changes only the signs on any fixed support, and reversal bijects the supports by reflecting the interval. Both preserve $S_n$. To verify completeness, enumerate unit constant coefficients and bound the coefficient of $T^j$ by $\binom dj 2^{d-j}$ using the roots. Remove polynomials with a root at $1$ or $-1$, and remove the three irreducible cyclotomic quadratics. Test the strict outer radius bound on $P$ and its reversal by the Schur recursion. A real polynomial $f$ with leading and constant coefficients $c,b$ has all roots in the open unit disk precisely if $|b|<|c|$ and $`(cf-bf^*)/T`$ has all roots there, where $`f^*`$ is the reversal. On the unit circle $`|f^*|=|f|`$. If either polynomial is strictly stable then $f$ has no boundary root, so Rouché's theorem gives the same count for $`cf-bf^*`$ as for $f$ when $|b|<|c|$. The coefficient inequality is necessary by the product of the roots. Apply this test to $P(2T)$ for the radius bound of two.

| $P$ | $k$ | $g(Z)$ | quotient bound | deterministic states | $S_{32}$ |
| --- | ---: | --- | ---: | ---: | ---: |
| $T^2-T-1$ | 7 | $Z^2-29Z-1$ | $53/27$ | 3 | 2,178,309 |
| $T^3-T-1$ | 16 | $Z^3-90Z^2+5Z-1$ | $413/83$ | 468 | 306,831,859 |
| $T^3-T^2-1$ | 6 | $Z^3-10Z^2+Z-1$ | $27/7$ | 32 | 70,037,029 |
| $T^3-T^2-T-1$ | 5 | $Z^3-21Z^2-Z-1$ | $35/18$ | 4 | 85,626 |
| $T^3-2T^2+T-1$ | 8 | $Z^3-90Z^2+5Z-1$ | $197/83$ | 7 | 832,040 |

In each row $G=g(T^k)=PU$ in $\mathbb Z[T]$. One coefficient of $G$ dominates the others with margin $e=2\max_i |G_i|-\sum_i |G_i|>0$. At the index obtained by adding its index to the index of a largest coefficient of an arbitrary polynomial $B$, convolution gives $`\|GB\|_\infty\ge e\|B\|_\infty`$. Hence for every signed multiple $F=PB$, the identity $GB=UF$ gives
```math
                           \|B\|_\infty\le \|U\|_1/e .
```
The table lists the exact ratios. This controls every accepted word uniformly in its length.

The signed digits of $F$ read from low to high determine the coefficients of $B$ successively since $P(0)=\pm1$. Keep a state consisting of the last $d$ coefficients of $B$, bounded in magnitude by the integer part of the displayed ratio. Start and finish with the zero state. Finishing with $d$ zeros allows the quotient to end, so the accepted words are exactly the signed multiples. Discard states that cannot occur on a path from zero back to zero. A support bit of zero reads a single digit zero. A bit of one reads either sign. Tracking the set of possible states after each bit gives a deterministic automaton counting each support once. The empty set of states may be discarded since it can never accept.

Let $A$ count the two possible support-bit transitions and let $v_0$ be the indicator of acceptance at each deterministic state. Starting from a given state, $v_n=A^n v_0$ counts the accepted length-$`n`$ supports. Integer arithmetic gives in every row
```math
   v_{91}\le 2^{41}v_{49}\quad\text{coordinatewise},\qquad
   S_n(P)^{42}\le2^{41n}\quad(0\le n\le90).
```
Multiplying the first inequality by any nonnegative matrix power $A^j$ extends the 42-step comparison to every $n\ge49$. Induction proves (1) at every length. The verifier checks the classification, exact polynomial divisions, automaton sizes, counts and inequalities. At the plastic number $S_{32}$ exceeds $2^{28}$, so the stronger exponent $7/8$ would already fail at width 32. [Exact verifier using the Python standard library](verify_cubic_signable_supports.py)

## One divisor simultaneously covers every substitution stride

Write $\beta^h=\gamma$ where $P$ is the minimal polynomial of $\gamma$. Irreducibility of $P(T^h)$ implies that $1,\beta,\ldots,\beta^{h-1}$ are linearly independent over $\mathbb Q(\gamma)$. Split the powers into their residue classes modulo $h$. A signed sum vanishes exactly when each lane vanishes separately at $\gamma$. Hence, with lane lengths $L_i$ summing to $a$, there are precisely $\prod_i S_{L_i}(P)\le2^{41a/42}$ signable supports.

For a fixed nonzero support polynomial of degree below $a$, a uniform degree-$`t`$ monic irreducible binary $Q$ divides it with probability at most $`2a\,2^{-t}`$ for $t\ge4$. This follows by counting at least $2^{t-1}/t$ degree-$`t`$ irreducibles and at most $a/t$ possible divisors of that degree. There are at most eighteen original quadratic and cubic polynomials in the listed symmetry classes and at most $a$ relevant positive strides per polynomial, since degree at least $a$ prevents a nonzero signed return. Units admitting no signed relation contribute only the empty support. The chance of any failure is at most
```math
                     36 a^2\,2^{41a/42-t}.
```
It tends to zero because $42/43-41/42=1/1806$. A passing divisor can be chosen by finite search. Reading every subset's endpoint together with its binary remainder modulo that divisor distinguishes all $2^a$ words, giving the endpoint bound in the statement. A uniform bound over substitutions of primitive units of unbounded degree remains open.
