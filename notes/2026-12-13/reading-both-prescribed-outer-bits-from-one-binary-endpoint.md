# Reading both prescribed outer bits from one binary endpoint

For any nonzero element $x$ of a field, write $S_j$ for the ordinary binary sums of $1,x,\ldots,x^{j-1}$ and $Y_j=|S_j|$, with $`S_0=\{0\}`$. At width $j\ge2$ and endpoint $z\in S_j$, write $`E_z\subseteq\{0,1\}^2`$ for its possible pairs of first and last bits. For $`a,b\in\{0,1\}`$ let $F_j^{ab}$ count the endpoints for which $`E_z=\{(a,b)\}`$. Every representation of one of these endpoints has this prescribed outer pair. Give each distinct endpoint unit weight.

At every width $n\ge2$ there is a **single** $2\le j\le n$ for which all four prescribed pairs satisfy

```math
              F_j^{ab}\ \ge\ \frac{Y_n-n-1}{\binom n2}.                    \tag{1}
```

In particular, set $D_n=\max_{2\le j\le n}\min_{a,b}F_j^{ab}$. Then

```math
                   D_n\le Y_n\le n+1+\binom n2 D_n.                       \tag{2}
```

Thus $\ln(1+D_n)=\ln Y_n+O(\ln(2n))$ uniformly in $x$ and $n$. The exponent of the original support can be read from the least numerous of the four single-pair populations, at one width chosen at that multiplier. A stronger density estimate below characterizes exponential growth by a positive fraction of endpoints at a positive fraction of widths. At the prime width $n=\lceil\log_2p\rceil$ with $\mathop{\rm ord}_p(x)>2n^2$, a uniform exponential lower bound for $D_n$ is consequently equivalent to Lehmer's conjecture. Identity (2) preserves any lower bound on $\ln Y_n$ up to $O(\ln n)$, including the sharp growing-degree scale. [Original-support bound and prime witnesses](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)

## Every prescribed pair and the loss from incompatible readings

Put $\chi_j=Y_j-2Y_{j-1}+Y_{j-2}$. Fix the desired pair $(a,b)$. Among the endpoints in $S_j$, let $L$ admit the *other* first bit $1-a$, and let $R$ admit the other last bit $1-b$. Write $B$ for those admitting the pair $(1-a,1-b)$ in a single representation. Deleting prescribed bits and factoring out an invertible power of $x$ gives

```math
           |L|=|R|=Y_{j-1},\qquad |B|=Y_{j-2},\qquad B\subseteq L\cap R .
```

The endpoints outside both $L$ and $R$ have exactly the desired outer pair. Inclusion and exclusion now gives an exact identity for each of the four pairs,

```math
                     F_j^{ab}=\chi_j+|(L\cap R)\setminus B|.                \tag{3}
```

The correction counts endpoints at which the two alternative bits can each be realized but cannot occur together. In particular $F_j^{ab}\ge\chi_j$ for *every* $a,b$ at the same $j$. Telescoping twice from $Y_0=1$, $Y_1=2$ gives

```math
            Y_n=n+1+\sum_{j=2}^{n}(n-j+1)\chi_j.
```

The weights sum to $\binom n2$, so some width has $\chi_j\ge(Y_n-n-1)/\binom n2$. This proves (1). The upper bound on $D_n$ uses $F_j^{ab}\le Y_j\le Y_n$. If $Y_n\ge e^{c n}$ for fixed $c>0$, the width in (1) satisfies $j\ge(c/\ln2)n-O(\ln n)$, because each individual prescribed-pair population has at most $2^{j-2}$ members. No choice of a different width for a rarer pair is needed.

For the sum of (3) over prescribed pairs, let $F_j=\sum_{a,b}F_j^{ab}$, let $T_j$ count endpoints with exactly three feasible pairs, and let $J_j$ count endpoints with exactly two opposite pairs. Then

```math
                 4\chi_j=F_j-T_j-2J_j .                                   \tag{4}
```

Indeed the loss in (3), summed over the four choices, counts missing pairs that use two individually feasible coordinates. The full product of the two coordinate projections is filled at a singleton, an adjacent pair or all four pairs. An opposite pair misses two points of that product and a triple misses one. The quantity $J_j$ also counts the endpoints whose two classes of representations cannot be connected by replacements on shorter intervals. [Proper-interval replacements and opposite outer pairs](../../solved-conjectures/research/lehmer-mahler-measure/binary-endpoint-relations-and-the-growth-of-geometric-subset-sums.md)

## How often a positive fraction of endpoints determines both bits

Write $v=\ln Y_n/n$, $r_j=Y_j/Y_{j-1}-1$, and $g_j=\min_{a,b}F_j^{ab}/Y_{j-1}$ for $j\ge2$. Then

```math
   2n(\cosh v-1)-1+\frac{r_n}{1+r_n}
       \ \le\ \sum_{j=2}^n g_j\ \le\ \frac{\ln Y_n}{\ln2}-1 .              \tag{5}
```

The lower bound is sharp for the injective binary word at every length. Equation (3) gives $g_j\ge r_j-r_{j-1}/(1+r_{j-1})$. Also $g_j\le r_j$, since every endpoint forcing one prescribed first bit lies outside the $Y_{j-1}$ endpoints admitting the other. Summing the lower bound gives

```math
  \sum_{j=2}^n g_j\ge -1+\frac{r_n}{1+r_n}
          +\sum_{j=1}^n\frac{r_j^2}{1+r_j}.
```

Here $r_1=1$. With $t_j=\ln(1+r_j)$ the summand is $2(\cosh t_j-1)$, and $\sum_j t_j=\ln Y_n$. Jensen's inequality proves the lower estimate in (5). On $0\le r\le1$ one has $r\ln2\le\ln(1+r)$ by concavity. Summing $g_j\le r_j$ proves the upper estimate. For an injective word, $Y_j=2^j$, $g_j=1/2$ at each $j\ge2$, and equality holds on the left.

In particular if $Y_n\ge e^{c n}$ with fixed $c>0$, put $\delta=(\cosh c-1)/2$. Since $0\le g_j\le1$, (5) guarantees at least $\delta n$ widths with $g_j\ge\delta$ for large $n$. At every such width, **each prescribed pair is forced on at least $\delta/2$ of all distinct full endpoints**, by $Y_j\le2Y_{j-1}$. Conversely, if each pair is forced on at least an $\eta$ fraction of full endpoints at at least $\lambda n$ common widths, then $\ln Y_n\ge\lambda\eta(\ln2)n$ by (5). This gives an equivalent positive-density formulation at the original multiplier, using only the four corner translates at each width. On a slow sequence $v\to0$, (5) still gives $\sum_j g_j\ge n v^2-1$.

## The same count at two block boundaries

The same inclusion and exclusion works when each outer block has any fixed length $b\ge1$. Take $n=mb$ with $m\ge2$, and fix one forbidden endpoint in $S_b$ for the left block and one for the right block. At block width $i\ge2$, count full endpoints for which every representation avoids the prescribed left endpoint and also avoids the prescribed right endpoint. The two sets of full endpoints permitting the respective forbidden readings have size $Y_{(i-1)b}$ each. The set permitting them together has size $Y_{(i-2)b}$. Thus the avoidance count exceeds or equals $Y_{ib}-2Y_{(i-1)b}+Y_{(i-2)b}$, for every pair of forbidden block endpoints. At one common $2\le i\le m$, all these avoidance counts are at least

```math
                 \frac{Y_{mb}-1-m(Y_b-1)}{\binom m2} .                    \tag{6}
```

This conclusion concerns which block endpoints can be ruled out from the total. At $b=1$ ruling out one choice forces its complement, giving the two-bit recovery statement. Equations (1)–(6) hold in a single prime field with the original powers. A uniform exponential lower bound for the four populations in (1) remains open.
