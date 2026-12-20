# Averaging all pair tests for equal sums

The [parity approximation test](an-operator-norm-test-from-parities-of-equal-sums.md#a-finite-matrix-inequality) takes independent rows over the two-element field. We can use every pair simultaneously, with a baseline given by the complete graph. A fixed fractional improvement over its norm would suffice.

## The complete graph bound

Use the [same prime inputs and spaced sets](an-operator-norm-test-from-parities-of-equal-sums.md#a-finite-matrix-inequality). The ordered $k$ sites of $S$ give residues $w_i=x^{s_i}$ represented by integers in $[0,p)$. Write $D$ for the $\binom k2$ by $k$ matrix with row $d_{ij}$ having a one at $i$, a minus one at $j$ and zeros elsewhere for $i<j$. Let $\Pi=I-\mathbf1\mathbf1^{\mathsf T}/k$. Then

~~~math
                         D^{\mathsf T}D=k\Pi .
~~~

Fix predicted parity bits $q_{ij}(S)$ before drawing $S$, of bounded degree modulo two in the membership bits. Allow also the more general [bounded-degree condition on masks](an-operator-norm-test-from-parities-of-equal-sums.md#an-explicit-matrix-of-differences-of-exponents). For each set seek rows

~~~math
             v_{ij}=\frac4p c_{ij} w^{\mathsf T}-2z_{ij},\qquad
             z_{ij}\mathbf1\equiv q_{ij}(S)\pmod2
~~~

with $c_{ij}$ integers and $z_{ij}$ integer rows. Stack them into $V$. The choices of these rows can depend on the entire set. The errors $D-V$ are of the required form with $A=D+2Z$, where $Z$ has rows $z_{ij}$.

On the sequence forced by failure of uniform growth, for each fixed $\epsilon>0$,

~~~math
    \boxed{\displaystyle
       \Pr\left(\exists V:\ \|(D-V)\Pi\|_{2\to2}^2\le(1-\epsilon)k
                         \ \middle|\ S\text{ successful}\right)
                             \le e^{-\Omega(k)} .}                     \tag{1}
~~~

Here success means that $S$ admits a balanced zero signing. With all $q_{ij}=0$, choosing $V=0$ gives exactly $k$ for the squared norm in (1). The estimate also allows nonzero predictions. Thus to prove growth it would suffice to reach a fixed fractional saving on the baseline for all but an exponentially small fraction of spaced sets at every sufficiently sparse eligible input with $k$ sufficiently large.

## Adding the mismatch bounds

Write a successful signing as $e_i=(-1)^{b_i}$. For any fixed matching $M$ on the ranks, the rows of $D$ on $M$ are independent modulo two. By the [parity prediction bound](an-operator-norm-test-from-parities-of-equal-sums.md#a-change-of-sign-coordinates), for every fixed $\tau>0$ outside an exponentially small fraction of successful sets, **every** successful signing has at least

~~~math
                   |M|/2-\tau k
~~~

mismatches between $b_i+b_j\bmod2$ and $q_{ij}(S)$ on $M$. This is an absolute error on scale $k$ and works for small matchings too. In the cited proof take $I$ of size $|M|$ and the advantage in the last box argument to be $\tau k$. A smaller fixed advantage, if necessary, gives this same inequality.

Since $k$ is even, partition the edges into $k-1$ perfect matchings. To see this, use vertices $\infty$ and the residues modulo $k-1$. Pair $\infty$ with $a$ and pair $a+i$ with $a-i$ for $1\le i\le(k-2)/2$, one matching for each $a$. Each finite pair has a unique midpoint. Take a union bound over these matchings. Every mismatch contributes at least four to $`\|(D-V)e\|_2^2`$ by the mod-four calculation, and $\Pi e=e$. Thus

~~~math
          k\|(D-V)\Pi\|_{2\to2}^2
                     \ge 4(k-1)(k/4-\tau k).
~~~

Take $\tau$ sufficiently small relative to $\epsilon$ and then $k$ large. This proves (1).

The same argument gives a weighted form. Take any fixed weights $0\le\lambda_{ij}\le1$, and write $W$ for their diagonal matrix on edges. Within each matching include all the nested subsets cut out by $\lambda_{ij}\ge t$ for $0\le t\le1$. There are at most $k/2+1$ different subsets per matching. Integrate the simultaneous bounds in $t$ and add them to obtain

~~~math
          \|W^{1/2}(D-V)\Pi\|_{2\to2}^2
                   \ge\frac2k\sum_{i\lt j}\lambda_{ij}-4\tau(k-1)
~~~

outside an exponentially small fraction of successful sets.

## A sufficient matrix inequality

A convenient equivalent form of the desired saving in (1) is

~~~math
     \Pi(D^{\mathsf T}V+V^{\mathsf T}D-V^{\mathsf T}V)\Pi
                                      \succeq\epsilon k\Pi .           \tag{2}
~~~

It follows by expanding the Gram matrix. For example one can take the $c_{ij}$ to be fixed functions of the two sorted positions $s_i,s_j$, then round $2c_{ij}w_l/p$ to the nearest integer to form $z_{ij,l}$ with ties broken deterministically. Each summand of $q_{ij}$ now depends on at most three sorted positions and has degree at most three in the mask bits. The choice can differ across edges and the rows are tested collectively. No such construction satisfying (2) on the required proportion of sets is known here.
