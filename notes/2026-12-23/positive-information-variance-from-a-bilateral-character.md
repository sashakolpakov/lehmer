# Positive information variance from a bilateral character

## The result

Let $\alpha$ be a nontorsion algebraic unit. For independent fair bits let

~~~math
     Y_n=\sum_{j=0}^{n-1}\epsilon_j\alpha^j,\qquad
     I_n=-\ln\Pr(Y_n=y)\big|_{y=Y_n},\qquad
     h=\lim_{n\to\infty}\frac{\mathbb E I_n}{n},\qquad
     v=\lim_{n\to\infty}\frac{\mathop{\mathrm{Var}} I_n}{n}.
~~~

The limits exist by the [native word limit theorem (8)](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word). We call the unit hyperbolic if none of its conjugates has modulus one.

**Theorem.** For every hyperbolic unit,

~~~math
                \boxed{\quad v>0\quad\Longleftrightarrow\quad
                         h<\ln2 .\quad}                                \tag{1}
~~~

In particular $v>0$ whenever the log Mahler measure $H$ of such a unit is less than $\ln2$, since $h\le H$. The result proves positivity at each fixed unit. It does not bound $v$ away from zero uniformly over small $H$.

In fact, at any unit, $h=\ln2$ is equivalent to absence of a collision between distinct binary words of any common length. A collision at length $n$ gives $`\mathbb E I_n<n\ln2`$ and hence $`h<\ln2`$ by subadditivity. Without collisions the information is constant. This proves one direction of (1).

For the other direction we first show that zero variance rate would force a symmetry of the posterior probability of each bit, even at a unit with conjugates on the circle.

## What the variance controls on a fixed block

Use a two-sided tape of independent fair bits indexed by $\mathbb Z$, and put $`\xi_i=2\epsilon_i-1`$. For a finite integer interval $A$ put

~~~math
    Y_A=\sum_{j\in A}\epsilon_j\alpha^j,\qquad
    \mathcal F_A=\sigma(Y_A,\epsilon_j:j\notin A),\qquad
    \mathcal G=\bigcap_{n\ge1}\mathcal F_{[-n,n]} .
~~~

Complete the fields by null sets. Enlarging $A$ decreases $`\mathcal F_A`$, since the added bits were disclosed. Consequently $\mathcal G$ is also the intersection over all finite intervals, and is invariant under shifting the tape. A common shift of the indices multiplies the reading by an invertible power of $\alpha$.

Fix an interval $B$ of length $l$. Let $b$ range over the $2^l$ patterns on $B$, with the uniform law. For $A\supseteq B$ set

~~~math
    q_{B,A}(b)=\Pr(\epsilon_B=b\mid\mathcal F_A),\qquad
    d_{B,A}(b)=\mathbb E[\ln(2^l q_{B,A}(b))\mid\epsilon_B=b].
~~~

Use $`q_B(b),d_B(b)`$ for the same quantities with $\mathcal G$ in place of $`\mathcal F_A`$. The realized posterior is positive almost surely. The exterior bits in $`\mathcal F_A`$ are independent of the reading and block, so the finite posterior is the one given $`Y_A`$ alone. Bayes' formula gives

~~~math
       d_{B,A}(b)=\mathbb E[I_A\mid\epsilon_B=b]
                           -\mathrm H(Y_{A\setminus B}),              \tag{2}
~~~

where $`I_A`$ is the information of the reading on $A$, and $`Y_{A\setminus B}`$ is the sum over the remaining positions. Indeed the conditional reading is a translate of this last sum. Entropies are in nats.

For disjoint intervals $`B_1,\ldots,B_s`$ in $A$, the centered conditional expectations in (2) are orthogonal projections onto mutually orthogonal spaces of centered functions of independent blocks. Thus

~~~math
     \sum_{j=1}^s\mathop{\mathrm{Var}}_b d_{B_j,A}(b)
                    \le\mathop{\mathrm{Var}} I_A,\qquad
     \boxed{\mathop{\mathrm{Var}}_b d_B(b)\le l v.}                       \tag{3}
~~~

Here is the limiting argument for the second inequality. As both endpoints of $A$ recede from fixed $B$, the finite posteriors converge in $L^2$ to $`q_B`$ by reverse martingale convergence. This is uniform once $A$ contains a sufficiently long centered interval, by nesting and the projection identity for the $L^2$ error. The formula

~~~math
    d_{B,A}(b)=2^l\mathbb E\big[q_{B,A}(b)\ln(2^l q_{B,A}(b))\big]
~~~

with $0\ln0=0$ gives convergence to $`d_B(b)`$ by bounded continuity. Tile a long interval $A$ by disjoint translates of $B$, discarding a fixed margin at each end. Shift invariance gives the same limiting variance for all interior blocks, with an error tending uniformly to zero as the margin grows. Divide the finite inequality by $`|A|`$, first let $`|A|`$ grow and then let the margin grow. The number of retained blocks divided by $`|A|`$ tends to $1/l$, proving (3).

## A flip symmetry forced by zero variance

For a site $i$ let $`T_i`$ flip that bit alone. Define

~~~math
     m_i=\mathbb E[\xi_i\mid\mathcal G],\qquad
     q_i=\Pr(\xi_i=s\mid\mathcal G)\big|_{s=\xi_i}
           =\tfrac12(1+\xi_i m_i).
~~~

We claim that

~~~math
      v=0\quad\Longrightarrow\quad q_i\circ T_i=q_i,\qquad
                                      m_i\circ T_i=-m_i
                                  \quad\text{almost surely}.          \tag{4}
~~~

Let $`q_{i,A}`$ denote the realized single-site posterior given $`\mathcal F_A`$. At finite $A\ni i$ Bayes' formula gives the pointwise identity

~~~math
           I_A-I_A\circ T_i
                   =\ln q_{i,A}-(\ln q_{i,A})\circ T_i.                \tag{5}
~~~

Indeed the probability of the reading after deleting site $i$ occurs in both numerators of the posterior and is unchanged by the flip. Along $A=[-n,n]$ the right side converges in $L^1$ to $`\ln q_i-(\ln q_i)\circ T_i`$. To see uniform integrability, given the observation the probability that the realized posterior is at most $e^{-t}$ is at most $2e^{-t}$, by summing over the two possible signs. The flip preserves the tape law.

Condition (5) on any fixed interval pattern $`\epsilon_B=b`$ with $i\in B$. By (2) the conditional mean of the left side equals $`d_{B,A}(b)-d_{B,A}(T_i b)`$. If $v=0$, (3) makes its limit zero for every pattern. Thus the limiting right side has conditional mean zero on every such cylinder. Increasing $B$ to the whole tape proves equality of the two log posteriors almost surely. This proves (4).

## An obstruction from a character

Suppose there are real numbers $`c_j`$ indexed by $\mathbb Z$ such that

* $`\sum_j|c_j|<\infty`$ and no $`c_j`$ belongs to $`1/2+\mathbb Z`$,
* infinitely many $`c_j`$ are nonintegral,
* $`Z=\exp(2\pi\mathrm i\sum_j c_j\epsilon_j)`$ is $\mathcal G$-measurable.

We show these conditions imply $v>0$ whenever $`h<\ln2`$. Independence gives

~~~math
           |\mathbb E Z|=\prod_{j\in\mathbb Z}|\cos(\pi c_j)|>0 .       \tag{6}
~~~

The factors are nonzero and their deficits from one are summable.

Let $`B_i=\{|m_i|<1\}`$ be the event that the sign is not determined. If $`h<\ln2`$, this event has positive probability. Indeed $\mathcal G$ is contained in $`\mathcal F_{[i,i+n-1]}`$, and the information about the first bit supplied by this last field is $`\mathbb E I_n-\mathbb E I_{n-1}`$ by independence and conditioning on that bit. The increments decrease by data processing to $h$, so

~~~math
        (\ln2)\Pr(B_i)\ge\mathrm H(\xi_i\mid\mathcal G)\ge\ln2-h.      \tag{7}
~~~

Suppose $v=0$. By (4), $`T_i`$ preserves $`B_i`$ and exchanges the two nonnegative weights

~~~math
     W_i^\pm=\frac{\mathbf 1_{B_i}\mathbf 1_{\{\xi_i=\pm1\}}}{1\pm m_i},
~~~

defined to be zero off $`B_i`$. Both have conditional mean $`\mathbf 1_{B_i}/2`$ given $\mathcal G$, so both are integrable even when a denominator approaches zero. Consequently

~~~math
      \tfrac12\mathbb E[\mathbf 1_{B_i} Z]
            =\mathbb E[W_i^+ Z]
            =e^{2\pi\mathrm i c_i}\mathbb E[W_i^- Z]
            =\tfrac12 e^{2\pi\mathrm i c_i}
                           \mathbb E[\mathbf 1_{B_i} Z].               \tag{8}
~~~

The middle equality changes variables by the flip, which multiplies $Z$ by the displayed phase on a negative sign. Thus $`\mathbb E[\mathbf 1_{B_i}Z]=0`$ whenever $`c_i`$ is nonintegral.

But the events $`B_i`$ are translates of $`B_0`$. Independence on disjoint finite sets of sites and approximation in $L^2$ by cylinder functions give

~~~math
       \mathbb E[\mathbf 1_{B_i}Z]\ \longrightarrow
                \ \Pr(B_0)\mathbb E Z\qquad (|i|\to\infty).
~~~

This is nonzero by (6) and (7), contradicting (8) along the nonintegral indices. No smallness assumption on the individual phases is needed.

## Constructing the character for a hyperbolic unit

Let $`F(T)=\sum_{r=0}^d F_r T^r`$ be the minimal polynomial. In the following sums $z$ runs over its roots. Take

~~~math
        c_j=
        \begin{cases}
            \displaystyle\sum_{|z|<1}z^j,& j\ge0,\\[4pt]
            \displaystyle-\sum_{|z|>1}z^j,& j<0 .
        \end{cases}                                                     \tag{9}
~~~

The two root sets are nonempty by the unit norm and hyperbolicity. The sequence is real by conjugation symmetry and decays exponentially at both ends. All entries are algebraic integers, since negative powers of units are integral, so none is a nonintegral half-integer. Infinitely many entries on the positive side are nonintegral. Otherwise exponential decay would force the power sums there eventually to vanish identically. A string of as many consecutive zeros as there are contracting roots is impossible by invertibility of their Vandermonde matrix and nonvanishing of the roots.

At every integer index the difference between $`c_j`$ and the sum of contracting powers is an integer, by the trace of $\alpha^j$ and absence of unit-circle roots. Hence

~~~math
                     \sum_{r=0}^d F_r c_{j+r}\in\mathbb Z
                                    \qquad(j\in\mathbb Z).
~~~

Two words on an interval giving the same reading differ by an integer Laurent polynomial divisible by $F$ in the integer Laurent polynomial ring. This follows by clearing negative exponents and dividing by the monic $F$. The displayed relation therefore makes their phase sums equal modulo one. Together with the disclosed exterior bits this determines $Z$ from every $`\mathcal F_A`$. Thus $Z$ is $\mathcal G$-measurable, proving (1).

When unit-circle roots occur, the contracting and expanding sums alone need not agree modulo integers. The construction (9) does not settle positivity in that case. The block estimate (3) and the flip implication (4) still apply.
