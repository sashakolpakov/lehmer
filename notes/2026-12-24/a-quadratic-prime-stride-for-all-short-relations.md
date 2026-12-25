# A quadratic prime stride for all short relations

## Excluding every relation at one power

Let $\delta$ be a nontorsion algebraic unit with exponent gcd one in its minimal polynomial. This means the gcd of the positive exponents with nonzero coefficients is one. Fix an integer $r\ge2$. For an integral Laurent polynomial $F$ let $`\|F\|_1`$ be its sum of absolute coefficients. We count repeated terms in this cost. Let $g(F)$ be the gcd of the differences of its occupied exponents whenever there are at least two of them.

There is an absolute constant $C$ such that with $Q=C r^2\ln(2r)$ we have

~~~math
   \boxed{\displaystyle
     q\ge Q,\ q\text{ prime}
          \quad\Longrightarrow\quad
          F(\delta^q)\ne0\quad(0<\|F\|_1\le r).}                      \tag{1}
~~~

There is no degree bound. In particular, every nonzero relation $F$ of cost at most $r$ at $\delta$ satisfies

~~~math
   \boxed{\begin{aligned}
        q^v\mid g(F),\ q\text{ prime},\ v\ge1
           &\quad\Longrightarrow\quad q\lt Q,\qquad q^v\ll r Q,
        \\ \text{if all coefficients are }0,\pm1,\quad
           &\hspace{48pt} q^v\ll r^{3/4}Q .
   \end{aligned}}                                                     \tag{2}
~~~

In the second line the same prime power divisibility is assumed. This lowers the [earlier cubic prime threshold](../2026-12-23/large-prime-strides-at-the-original-multiplier.md#removing-the-hypothesis-on-conjugate-quotients) by a factor of order $r$. For [positions lying in a progression](counting-rotations-of-a-short-relation-in-a-progression.md) the threshold can be nearly linear.

## The height bound with arbitrary multiplicities of signed terms

For any nontorsion algebraic unit $\beta$ and nonzero relation $G$ of cost at most $r$ and span $D$,

~~~math
                  D h(\beta)\ge c/r                                 \tag{3}
~~~

where $h$ is the absolute logarithmic height. Although the [inverse linear bound](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#a-bound-for-each-individual-root) was stated in terms of the number of **distinct** positions under a coefficient size hypothesis, the proof with parameter $r$ gives (3) without that hypothesis. Here are the details.

Translate the exponents into $[0,D]$ and let $b$ be the multiplicity at $\beta$, so $`1\le b<r`$. Take $Y=A b r\ln(2r)$ for an absolute constant $A$ sufficiently large. The [prime count](how-many-prime-powers-of-a-root-are-roots-of-the-same-sparse-polynomial.md#a-bound-for-the-primes) and [prime interval argument](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#many-nonzero-tests-with-prime-exponents) give $\gg Y/\ln(4Y)$ primes $p$ in $[Y,4Y]$ with $G(\beta^p)\ne0$. This uses only that the number of positions and the cost are both at most $r$.

If $D h(\beta)\le c/r$, $c\le1$, the [mean square proof (5)](a-mean-square-bound-for-dilates-of-a-sparse-relation.md#coefficient-concentration-at-a-relation) works with parameter $r$. Formally pad the exponent set by zeros if $D+1\ge r$. Otherwise use the same argument without padding. Each difference has height at most $1/r$, the discriminant bound uses this height only, and the diagonal estimate uses that $G$ vanishes, with no lower bound on the size of its support. Thus the sum over exponents through $4Y$ of the normalized mean squares is $\ll Y r^{3/2}\ln^2(2r)$. At every indicated prime the [norm estimate (3)](an-inverse-linear-bound-for-sparse-signed-relations-at-any-unit.md#the-factor-from-multiplicity) gives at least $Y^{2b}\exp(-8Y c/r)$ per mean square. With $c\le1/(64A)$ this is impossible for large $r$, since the lower bound is at least $r^{2b}(2r)^{-b/8}$. At bounded $r$ one such prime with $Y\ge2r$ gives $D h(\beta)\ge(\ln2)/(4Y)$ by the trivial normalized upper bound $r^2$. This proves (3).

## Descent through powers of one prime

Suppose there is a relation at $\delta^{q^v}$. We apply this when $q^v\mid g(F)$, after shifting the exponents and dividing them by $q^v$. Use the [extraction for a prime power (3)](../2026-12-23/a-universal-divisor-for-the-gcd-of-a-primitive-return.md#extracting-a-root-without-losing-degree). It gives $M=q^v/B$ with $B=1$ for odd $q$ and $`B\in\{1,2\}`$ for $q=2$, and a unit $\gamma$ with

~~~math
           \gamma^M=\pm\delta^{q^v},\qquad
           \mathbb Q(\gamma^m)=\mathbb Q(\gamma)
                                \quad(m\mid M).
~~~

Change the sign of the variable if needed and take a minimal nonempty vanishing selection of the signed terms at $\gamma^M$. Write its polynomial after translation as $G$, with least exponent zero and degree $D$. It retains cost at most $r$, and retains the signed coefficient restriction if present. The [gap bound](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#gaps-in-a-minimal-relation) gives $D h(\gamma^M)\le r\ln r$ by summing the gaps. Consequently, for every $m\mid M$ with $M/m\ge Q$,

~~~math
      D h(\gamma^m)\le r\ln r/Q\le 1/(Cr),\qquad G(\gamma^m)\ne0,      \tag{4}
~~~

using (3) and increasing $C$.

For $m=q^j$ as in (4), the minimal polynomials of $\gamma^M$ and $\gamma^m$ are congruent modulo $q^{j+1}$ by the [prime power trace congruence](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#descent-through-prime-powers) and the equal fields at all intermediate powers. Thus $G(\gamma^m)\in q^{j+1}\mathbb Z[\gamma]$. If $d=\deg\gamma$, then

~~~math
       q^{j+1}\le |N_{\mathbb Q(\gamma)/\mathbb Q}G(\gamma^m)|^{1/d}
                    \le r\exp(Dh(\gamma^m))<2r.                      \tag{5}
~~~

For $q\ge Q$ take $v=1$ and $m=1$ to obtain (1). For arbitrary $q$ let $j$ be least with $q^{j+1}\ge2r$. Then $`q^j<2r`$. If $q^v\ge4rQ$, we have $M/q^j\ge Q$, so (5) is a contradiction.

With signed coefficients the right side of (5) improves to $`C_1 r^{3/4}`$. Indeed at $\beta=\gamma^m$ the diagonal terms in the normalized mean square of $G$ are at most $r$ in total. Every off-diagonal entry has magnitude $\ll \sqrt{D h(\beta)}$ by the [radially weighted estimate (4)](a-mean-square-cost-for-short-multiples-at-prime-powers.md#a-simultaneous-bound-on-the-cross-terms) at the first exponent. This estimate needs only $\deg\beta\le D$ to ensure $\ln M(\beta)\le D h(\beta)$, and otherwise uses no vanishing at $\beta$. Here $\deg\beta=\deg(\gamma^M)\le D$ by $G(\gamma^M)=0$. Thus the normalized mean square is $O(r^{3/2})$ by (4). The geometric mean bound, restoring the factor $\exp(Dh(\beta))$, gives the improvement. Now use the least $j$ with $`q^{j+1}>C_1r^{3/4}`$ to finish (2).

## A partition at the original prime

For every odd prime $p$ put $`n=\lceil\log_2 p\rceil`$ and take $`x\in\mathbb F_p^\times`$ of order at least $n$. Set

~~~math
     A_n(x)=\sum_{0\le i\lt n}\{0,x^i\},\qquad s=n^{-1}\ln|A_n(x)|.
~~~

Suppose $s$ is sufficiently small. There is an absolute $c>0$ and a **single integer** $1\le e\ll ns/\ln(1/s)$ such that the following holds simultaneously for integers $2\le r\le\exp(c\ln(1/s)/s)$. Call a relation primitive if no proper nonempty selection of its signed terms reads zero. For any primitive relation $F$ at $x$ of cost at most $r$ and span at most $cn/s$,

~~~math
          e\mid g(F),\qquad g(F)/e
                \text{ satisfies both bounds in (2) in place of }g(F).
                                                                         \tag{6}
~~~

Here the last bound in (2) still assumes signed coefficients. One-site relations cannot intervene. The $n$ distinct singletons and zero give $ns\ge\ln(n+1)$, so $\ln(1/s)/s\le n$ and choosing $c$ small ensures $`r<p`$. To prove (6), use the [common lift at the same prime](../2026-12-23/large-prime-strides-at-the-original-multiplier.md#the-same-prime-and-the-same-length). After translation all exponents of a primitive relation are divisible by $e$, and dividing them by $e$ gives a relation at a unit $\delta$ satisfying the hypotheses of (1). This preserves the coefficient list. Apply (2).

For every prime $q\ge Q$, color the original $n$ sites by $j\bmod q$ at site $i=b+ej$, where $`0\le b<e`$. Each of the $q$ classes is free of all relations of cost at most $r$. Indeed any such relation has a primitive part, and by (6) its sites all have the same $b$. Their common color contradicts (6). Taking $Q\le q\le 2Q$ by Bertrand gives a class of at least $n/(2Q)$ sites on which **all multiset sums of at most $\lfloor r/2\rfloor$ terms are distinct**, including across lengths.

For $m=\lceil n/(2Q)\rceil$ and $u=\lfloor r/2\rfloor$ this gives

~~~math
                        |A_n(x)|\ge
                  \sum_{j=0}^{\min(m,u)}\binom m j .                 \tag{7}
~~~

Only the subsets are used here. For example, if $s$ is so small that $r=\lfloor (n/\ln(2n))^{1/3}\rfloor$ is allowed, both $m$ and $u$ are at least a constant times $r$. Formula (7) on its own falls short of a uniform exponential lower bound.

In the other direction, two primitive relations of cost at most $r$ on the original list with different valuations of their exponent gcds at a prime $q\ge C r^2\ln(2r)$ force

~~~math
                     s\gg\frac{\ln\ln(3r)}{\ln(3r)} .
~~~

Indeed if (6) applies these valuations both equal the valuation of $e$. Otherwise $s$ is bounded below by an absolute constant or $\ln r>c\ln(1/s)/s$. Split the latter case at $s=1/\sqrt{\ln(3r)}$ to get the assertion.
