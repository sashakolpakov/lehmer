# One sparse binary word for all prefixes in a prime cycle

Here is a word problem involving only arithmetic modulo a prime. It asks whether there exists **one fixed stride** for which some input word cannot be followed by binary outputs on the allowed sites. The same binary output must work at every prefix. We also give a stronger version in which many different input arrays have to agree on a single binary array.

## The question in a cyclic group

Let $p$ be an odd prime, $`n=\lceil\log_2 p\rceil`$ and $x$ a nonzero residue of multiplicative order at least $n$. Set

~~~math
      w=\lceil\log_2\log_2(4n)\rceil,\qquad
      C_x=\left\{\sum_{h=0}^{w-1}c_h x^h\bmod p:
                          c_h\in\mathbb Z,\ |c_h|\le n^3\right\}.
~~~

For a stride $q\ge2$ and an integer input word $`u_0,\ldots,u_{n-1}`$, allow a bit $`b_j`$ only when $q\mid j$, setting $`b_j=0`$ elsewhere. A representation is a choice of these bits and residues $`y_0,\ldots,y_n\in C_x`$ such that

~~~math
           \boxed{\displaystyle
               u_j-b_j=y_j-xy_{j+1}\pmod p
                          \quad(0\le j\lt n).}                          \tag{1}
~~~

Both endpoints are free within $`C_x`$. Equivalently one sequence of bits and a single initial $`y_0`$ have to satisfy

~~~math
          \sum_{j\lt k}(u_j-b_j)x^j=y_0-x^k y_k\bmod p
                         \qquad(1\le k\le n).
~~~

Indeed consecutive prefix identities give (1) by cancelling a power of $x$.

**Question.** Is there an absolute $q\ge2$ such that for every sufficiently large prime $p$ and every eligible $x$, at least one binary input word has no representation?

**Theorem.** The question is equivalent to uniform exponential growth of ordinary binary subset sums at all such $p,x$. The assertion stays equivalent if one replaces binary inputs by integer digits in $[-n,n]$, or even by arbitrary digits from

~~~math
      B_x=\left\{\sum_{h=0}^{w-1}a_h x^h\bmod p:
                          a_h\in\mathbb Z,\ |a_h|\le n\right\}.
~~~

One may also test just the final prefix, require $q$ prime, or require the assertion on a density-one set of primes for every multiplier of order in $(\sqrt p,(p-1)/2]$. Thus an affirmative answer in any of these formulations would suffice. The answer remains open.

Under failure of uniform growth, we prove substantially more than the negation. Fix any dimension $a\ge1$ and any integer $Q\ge2$. For a positive lower proportion of the primes in each sufficiently large dyadic interval there is a single multiplier $x$ with

~~~math
                    p^{1/2+\beta}<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2
~~~

for some $\beta>0$ depending on the fixed choices, working for **every** $1\le q\le Q$ and every residue $c$ modulo $q$ as follows.

* Give each of the $a$ coordinate directions its own arbitrary input array on $[0,n)^a\cap\mathbb Z^a$, with entries in $`B_x`$.
* For each such tuple of inputs one binary array $b$ works in all the directions. Its ones are confined to the sites $v$ with $`\sum_i v_i\equiv c\bmod q`$.
* On every coordinate line in every direction (1) holds with the input from that direction and the bits of the shared array. Each line can choose its own sequence of $`y_j`$ in the same $`C_x`$.

This stronger requirement offers another sufficient obstruction. Fixing even one pair $a,Q$ and ruling out the simultaneous property at every eligible multiplier for every sufficiently large prime would establish growth.

## Counting the final values

Write $`A_n(x)=\sum_{j<n}\{0,x^j\}`$ in the additive group. For a multiplier where every binary word satisfies even the final-prefix requirement, we have

~~~math
         A_n(x)\subseteq C_x-x^n C_x+
                               \sum_{j\lt n,\ q\mid j}\{0,x^j\} .
~~~

Consequently

~~~math
             \ln |A_n(x)|\le \lceil n/q\rceil\ln2
                            +2w\ln(2n^3+1)
                          = (n/q)\ln2+o(n).
~~~

If $`\ln|A_n(x)|\ge c_0 n`$ uniformly, take any prime $`q>(\ln2)/c_0`$. This proves the affirmative assertion in all variants under uniform growth.

For the array version with all binary inputs available, prescribing the independent final values on the $a n^{a-1}$ lines gives $`|A_n(x)|^{a n^{a-1}}`$ possible tuples. The shared array has at most $\lceil n/q\rceil n^{a-1}$ available sites, by looking along the first axis. Thus the same argument gives the stronger upper bound $(\ln2)n/(aq)+o(n)$.

## Choosing one unit for all the strides

Assume uniform growth fails. By the [equivalence for the ordinary sums](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums), there are nontorsion algebraic units of arbitrarily small positive log Mahler measure. For the fixed $a,Q$ we can choose such a unit $\alpha$ of degree $d$ so that

~~~math
         H=\ln M(\alpha)<1/(100aQ),\qquad
             \mathbb Q(\alpha^q)=\mathbb Q(\alpha)
                                         \quad (1\le q\le Q).         \tag{2}
~~~

For completeness the [torsion quotient argument](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) gives (2) for every exponent, including composite ones. Group the conjugates of a small-measure unit according to whether their quotient is torsion. The groups have the same size by Galois transitivity. Their products form one conjugacy class and two different products cannot have torsion quotient. Indeed raising the ratio of representatives to that common size gives the ratio of the products up to a root of unity. The sum of the positive log moduli is unchanged, since all members of a group have equal modulus. Take one such product as $\alpha$.

Let $P$ be its minimal polynomial. By the [fixed-source order estimate](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source) there are square reductions $x$ of $\alpha$ in the displayed order interval on a set of primes of lower dyadic relative density at least $1/(4d)$, with $\beta$ depending on $d$. This is the only use of the stronger order estimate. For the unrestricted equivalence it suffices to use the [prime construction](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) at arbitrarily large auxiliary widths. In either case we use the actual bit lengths $n$ of the resulting primes. The representation below works at **every** root of $P$ modulo every sufficiently large prime.

## Getting the states at all prefixes simultaneously

First take input digits given by ordinary integers of absolute value at most $nw$. For each direction $i$ extend its integer array $`u_i`$ by zero to $\mathbb Z^a$. As in the [bounded Green function construction](prescribing-bits-and-controlling-conditional-bias-in-torus-lifts.md#changing-the-target-at-selected-bits), a bounded sequence $g$ on $\mathbb Z$ satisfies $`P(S)g=\mathbf1_{\{0\}}`$ for the backward shift. Convolve $`u_i`$ with $g$ along direction $i$ to get a real lift $`v_i`$. Then

~~~math
                 P(S_i)v_i=u_i,\qquad |v_i|\le n^2 w\|g\|_\infty .
~~~

The phases $`v_i\bmod1`$ satisfy the homogeneous equations.

Use the [sparse correction construction](sparse-torus-coding-with-nearly-independent-binary-solutions.md#using-a-sparse-set-for-the-correction) at $m=q$. In that construction the number of active residues is exactly one by (2), and the minimal polynomial of $\alpha^q$ has log measure $`qH<1/(100a)`$. These are the only conditions needed there, so the same proof applies to this prescribed stride. We obtain a common binary $b$ on the required sites and lifts $`v_i'`$ with $`P(S_i)v_i'=b`$, bounded uniformly over $n$ and all inputs. Take the maximum bound over the finitely many $q,c$. Thus on each line the integer sequence $`z=v_i-v_i'`$ satisfies

~~~math
                u_j-b_j=\sum_{k=0}^d P_k z_{j-k},\qquad
                     |z_j|\le C_{P,a,Q}n^2w
~~~

where $`P(X)=\sum_{k=0}^d P_k X^k`$. This identity uses the extended arrays also at positions before the word.

Define for each $j$

~~~math
        y_j=\sum_{h=0}^{d-1} x^h
                          \sum_{k=h+1}^d P_k z_{j+h-k}\pmod p .
~~~

Subtract $`xy_{j+1}`$. The constant contribution is $`\sum_{k\ge1}P_kz_{j-k}`$, and the rest is $`-z_j\sum_{k=1}^d P_k x^k=P_0 z_j`$ modulo $p$. This gives (1) on every line with the same $b$. Because $P,a,Q$ are fixed, eventually $d\le w$ and $`C_{P,a,Q}n^2w\sum_k |P_k|\le n^3/2`$. Thus every state lies in the specified set with room for an additional correction.

Now choose input coefficients $`a_{j,h}\in[-n,n]\cap\mathbb Z`$ giving $`u_j=\sum_{h<w}a_{j,h}x^h`$ on a line. Replace the input there by the integer word

~~~math
        U_j=\sum_{i+h=j}a_{i,h}\qquad(0\le j\lt n).
~~~

Use only indices $`0\le i<n`$, $`0\le h<w`$ in such sums. We have $`|U_j|\le nw`$. Apply the preceding construction to these integer words on all lines. Put

~~~math
              L_j=\sum_{i\lt j\le i+h}a_{i,h}x^{i+h-j}
                          \qquad(0\le j\le n).
~~~

Then $`u_j-U_j=xL_{j+1}-L_j`$. Subtracting $`L_j`$ from the state for $`U_j`$ therefore gives a state for $`u_j`$ with no change to the output bits. Each $`L_j`$ has degree less than $w$ with integer coefficients bounded by $nw$. The final state is free, so terms passing the end are included without any extra positions. This proves the simultaneous property and completes the equivalence.

In fact for a fixed choice of all the input coefficients, the binary output array and the integer coefficients representing all the states may be taken the same at every root of $P$ in all primes of that bit length. Only the evaluation of the state polynomials depends on the root.

Only the facts $w\to\infty$ and $w\ln n=o(n)$ were used about the width. The width can grow arbitrarily slowly subject to these conditions. The open issue is to find a fixed stride for which every eligible multiplier at every sufficiently large prime fails on at least one word.
