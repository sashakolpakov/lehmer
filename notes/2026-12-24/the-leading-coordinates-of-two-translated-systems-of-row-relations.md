# The leading coordinates of two translated systems of row relations

## A smaller loss for random rows

Let $p>2^{n-1}$ be an odd prime and $x$ have multiplicative order at least $n$ modulo $p$. For a set $J$ of positions in $[0,n)$ let $`S_J(x)`$ be the natural logarithm of the number of distinct binary sums on $J$. A row consists of the positions with a fixed residue modulo a stride $q$.

**Theorem.** For sufficiently large $n$, let $2\le Q\le n/2$. Except for $O(\ln n/\ln Q)$ primes $q\in[Q,2Q]$, sample $m$ distinct rows uniformly, $1\le m\le q$. One may discard a number $D$ of the sampled rows with

~~~math
    \boxed{\displaystyle
        \frac{\mathbb E D}m \ll
           \frac{m(\ln n)^3}{q(\ln\ln n)^{5/2}} .}                 \tag{1}
~~~

Every subset $J$ of positions in the retained rows satisfies $`S_J(x)\ge (\ln 2/68)|J|`$. Along sequences with $`S_{[0,n)}(x)=o(n)`$ the rate can be raised to $\ln 2-o(1)$ at the expense of multiplying the bound in (1) by any prescribed factor tending to infinity.

This saves a factor $\sqrt{\ln\ln n}$ in the [previous expected loss](expressing-one-more-residue-class-by-several-translated-relations.md#random-sets-of-rows-almost-as-large-as-the-stride) for the constant rate. Under the [extra hypotheses for exact injectivity](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#exact-injectivity-at-slow-inputs), all readings on the retained rows with digits from zero through $\lfloor n^C\rfloor$ can be made distinct for fixed $C\ge1$, with bound $`O_C(m(\ln n)^4/(q(\ln\ln n)^{5/2}))`$ instead. The fraction of the stride obtained by this argument still tends to zero.

## A dimension bound with missing coordinates

Put $K=\mathbb Q(T)$ and $G=\mathbb Z/q$. Represent the labels by $0,\ldots,q-1$. Suppose $W\subset K^C$ has dimension $d$, where $C\subset G$ misses $r$ labels. Translate a column by $g\in G$ by moving entry $i$ to $i+g$ modulo $q$ and multiplying it by $T^{-\lfloor(i+g)/q\rfloor}$. Write $`W_g`$ for the translated space. Define

~~~math
   W(g)=\{y\in K^{C\cup(C+g)}:
                       y|_C\in W,\quad y|_{C+g}\in W_g\}.
~~~

Then

~~~math
         \boxed{\displaystyle
       \frac1q\sum_{g\in G}\dim W(g)\le\frac{d^2+2dr}{q}.}          \tag{2}
~~~

For a nonzero column $y$ take the index minimizing $`q\,\mathop{\mathrm{ord}}_{T=0}(y_i)-i`$, with zero entries given infinite value. These finite values have distinct residues modulo $q$. Translation subtracts $g$ from every finite value, so it translates the minimizing index.

The set $S$ of possible minimizing indices on $W$ has size $d$. Vectors with distinct minimizing indices are independent since rescaling adds multiples of $q$ and the smallest value in a nonzero linear combination cannot cancel. Conversely choose one minimizing index and restrict to its coordinate kernel, lowering the dimension by one. Iteration gives $d$ distinct indices.

Write $U=G\setminus C$. The minimizing index of any nonzero column of $W(g)$ must lie in

~~~math
  \big((S\cup U)\cap((S\cup U)+g)\big)\setminus\big(U\cap(U+g)\big).
~~~

Indeed if the minimizing coordinate belongs to either of the two domains it still minimizes there. The average size of the displayed set is $((d+r)^2-r^2)/q$, proving (2).

## Applying the dimension bound to the height of the relations

Use the [admissible spaces and heights](expressing-one-more-residue-class-by-several-translated-relations.md#a-bound-on-the-number-of-forbidden-extensions) for a nontorsion algebraic unit $\alpha$ with $`0<H=\ln M(\alpha)\le1`$ and $\ln M(\alpha^q)=qH$. A row space over $K$ is admissible if every polynomial row annihilates the column of powers $\alpha^i$ at $T=\alpha^q$. Its height $h$ is the circle average of the log norm of its primitive tuple of maximal minors. For $u\ge1$ a label set is good if every nonzero admissible space supported there has height greater than $u$ times its dimension.

For a good set $A$ of size $m\ge1$, let $E$ consist of labels outside $A$ whose addition spoils goodness. We prove

~~~math
    \boxed{\displaystyle
         N=|E|\ll\frac{mu}{H}\sqrt{\ln(2u/H)} .}                    \tag{3}
~~~

For each $i\in E$ take the [witness space and local costs (5)–(6)](expressing-one-more-residue-class-by-several-translated-relations.md#one-equation-for-each-new-label). Each witness is supported on $`A\cup\{i\}`$ and gives an expression for coordinate $i$ in terms of $A$. Its costs are the nonnegative integers $`v_\pi(g_i)`$ at integral irreducibles other than $T$ and a nonnegative function $`\omega_i`$ on the unit circle. We integrate these costs using weights $\ln M(\pi)$ and normalized circle measure, respectively. The total for each witness is at most $u$.

We recall the needed form of the [comparison of expressions](expressing-one-more-residue-class-by-several-translated-relations.md#several-expressions-for-the-same-output). For any list of translates, let $B$ be the union of the translates of $A$, with $`b=|B|`$. Choose any set $O$ of outputs outside $B$ covered by translates of $E$. For each output use any nonempty selection of its available witnesses. Translate rows by the reciprocals of the factors on columns in (2), preserving the pairing. If $`2ub<qH`$, the sum $V$ of the witness spaces is admissible. On $C=B\cup O$ its column kernel has dimension $d\le b$. For common thresholds at the local costs let $P$ be their total, and let $`P_a`$ be the total positive excess above these thresholds of the pointwise minimum of the costs for output $a$. Integer thresholds are used at the irreducibles. The [height bounds (8)–(9)](expressing-one-more-residue-class-by-several-translated-relations.md#estimating-the-height-from-all-the-available-expressions) give

~~~math
     H|O|\le h(V)\le 2ub+dP+\tfrac d2\ln(1+q/d)
                                      +\sum_{a\in O} P_a .            \tag{4}
~~~

One can also include any translated witnesses with output in $B$ in this sum. To check this version, first include their slices with output coordinate zero along with the other slices on $B$. Adjoin their full spaces next at cost at most $u$ per rank increase, since the slices are already present. Resolve all disagreements at outputs outside $B$ as in the comparison proof. Each rank increase on $B$ costs at most $2u$, so all intermediate comparisons satisfy the same specialization bound. The space on $B$ obtained this way together with one expression per external output spans exactly the sum of all the witnesses. Indeed all the slices and differences belong to the sum, and every expression differs from the chosen one by a row on $B$ already included. This proves the claimed version of (4).

## Choosing two copies of one family

Assume $N>0$. Set

~~~math
  s=\sqrt{\ln(1000u/H)},\qquad \delta=e^{-s},\qquad
  j=1+\lceil s\rceil,\qquad k=\lceil16jq/N\rceil,\qquad
  b_0=km .
~~~

We may suppose $`b_0\le b_+=qH/(10^6u)`$, since otherwise $k\le17jq/N$ gives (3).

Use $k$ independent uniform translates. Let $O$ consist of labels outside $B$ covered at least $j$ times by translates of $E$, counting repetitions. Take the thresholds to be the entries of rank $\lceil(1-\delta)N\rceil$ in increasing order at each place. By the [quantile and sampling argument](expressing-one-more-residue-class-by-several-translated-relations.md#choosing-the-translates),

~~~math
     P\le u e^s,\qquad
     \mathbb E\sum_{a\in O}P_a\le qu\delta^{j-1}\le qH/1000,
     \qquad \mathbb E r\le q e^{-9j},
               \qquad r=|G\setminus(B\cup O)|.
~~~

In fact each fixed label has a binomial hit count with mean at least $16j$, so the probability of fewer than $j$ hits is at most $\exp(j-16j(1-e^{-1}))$. Given at least $j$ hits the first $j$ sources are independent uniform labels of $E$. For positive excess at a given place the costs of sources two through $j$ must all exceed the threshold, and the excess is bounded by the first cost. This gives the stated expectation. Hence we can choose a family with $r\le q e^{-4s}$ and $`\sum P_a\le qH/100`$ by Markov's inequality.

Let $W$ be the column kernel in (4). Take a second copy of the same family translated by $g$ chosen by (2). On the union of the two domains the column kernel of the combined system is exactly $W(g)$. In particular its dimension $d'$ satisfies

~~~math
    d'\le b_0(b_0/q+2e^{-4s})\le 3 b_0 e^{-2s},
~~~

using $s>2$ and $`b_0/q\le e^{-s^2}/1000`$. This step only doubles the number of translating sets.

Use (4) with $B'=B\cup(B+g)$ and $O'=(O\cup(O+g))\setminus B'$. Keep all the original witnesses of both systems, including those whose outputs are now in $B'$. The second translation does not change any local cost, since the wrap factors are powers of $T$. Composing two shifts differs from the shift by their sum modulo $q$ only by a common power of $T$ on the whole witness, which leaves its row space unchanged. The combined excess sum is at most $qH/50$ and $`2u|B'|\le4ub_0<qH`$. We have $`|O'|\ge q-r-2b_0\ge q/2`$. Consequently

~~~math
  qH/2\le 4ub_0+d' u e^s+\tfrac{d'}2\ln(1+q/d')+qH/50.             \tag{5}
~~~

The middle two terms are each at most $`u b_+`$. For the logarithmic term use monotonicity of $t\ln(1+q/t)$ and $`q/b_+=1000e^{s^2}`$ to bound it by

~~~math
    \tfrac32 b_+ e^{-2s}(s^2+2s+7)\le b_+ \qquad (s\ge2).
~~~

Now (5) contradicts $`u b_+=qH/10^6`$, proving (3).

## Returning to the prime

The [greedy sampling and transfer proof](expressing-one-more-residue-class-by-several-translated-relations.md#greedy-sampling-and-the-prime-cycle) applies unchanged with (3), giving expected discarded fraction

~~~math
       \ll\frac{mu}{qH}\sqrt{\ln(2u/H)} .
~~~

Indeed the bound on forbidden labels applies after every history of successful extensions. When the right side is small, $`mu<qH`$ as required for the lattice argument there. The common lift has $H\gg(\ln\ln n/\ln n)^3$ and transfer loss at most $0.000006$ per site, tending to zero at a slow full word. A sufficiently large fixed $u$ in the [Gaussian estimate (4)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#a-deterministic-inequality-for-the-row-labels) gives (1). For the improved rate at slow inputs take $u$ tending to infinity no faster than the prescribed factor and at most $\ln n$. For the digit statement take $u=(C+1)\ln n$ and use the reducing unit and norm estimate of the same transfer proof.
