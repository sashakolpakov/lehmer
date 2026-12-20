# Full coordinate lines through a representative of a sum

Let $A$ be the set of subset sums of $x_1,\ldots,x_n$ in an abelian group. Thus $mA$ is the image of the integer cube with digits $0,\ldots,m$. Choose a real linear functional with rationally independent coefficients $w_i$. In any digit box keep the unique vector of largest score for each sum in the image. Write $R_m$ for the retained vectors at cap $m$.

For $u\in R_m$ call position $i$ **full** if replacing $u_i$ by **any** value from zero to $m$, while keeping all other digits exactly as they are, leaves a vector of $R_m$. The new sum can be different. Conditional on the other digits of a uniform representative, a full position is exactly uniform over the entire alphabet.

Fix integers $m\ge2$, $1\le a\le m/2$, and put

~~~math
     I=\{a,\ldots,m-a\},\qquad s=m-2a+1,\qquad
     K=\left\lfloor\frac{\ln|aA|}{\ln(a+1)}\right\rfloor .
~~~

For $U$ uniform on $R_m$ let $F(U)$ count the full positions at which $U_i\in I$. We may replace $K$ by any larger positive integer.

## A bound for one specified step

**Theorem.** Write $g_m=\ln(|(m+1)A|/|mA|)$. For $K>0$,

~~~math
 \boxed{\displaystyle
       e^{g_m}-1
          \le \frac{(1+1/s)^K-1}{K}
                                 \,\mathbb E F(U).}                   \tag{1}
~~~

If $K=0$, the list is identically zero and $g_m=0$.

Suppose the group has prime order $p$ of bit length $n$. Take

~~~math
     m\to\infty,\qquad \ln m=o(n),\qquad D=\ln p/\ln m,\qquad
     B=D/m=O(1),\qquad
     a=\lfloor m/\ln m\rfloor,\quad
     K=\lfloor\ln p/\ln(a+1)\rfloor.
~~~

For $0\le\delta\le1$ we have

~~~math
    g_m\ge(1-\delta)B
      \quad\Longrightarrow\quad
    \boxed{\displaystyle
       K-\mathbb E F(U)
          \ll D\left(\delta+\frac{\ln\ln m}{\ln m}\right).}           \tag{2}
~~~

Here the constant depends only on an upper bound for $B$. In fact $K\sim D$ and $K/s\le B(1+O((\ln\ln m)/\ln m))$. Use the mean value theorem in (1), with $(1+1/s)^K-1$ comparable to $B$, to get (2). This includes $B\to0$.

Thus when $g_m/B\to1$ almost all of the $(1+o(1))D$ interior positions of a typical representative are full. This strengthens the [conditional conclusion for an adaptive order](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#what-near-equality-requires-at-an-individual-step) by conditioning at each position on **every other digit at once**.

## Increasing a single coordinate

For a set of positions $S$ give coordinate $i$ cap $m_i=m+1_{i\in S}$ and write $R(S)$ for the representatives. If $v\in R(S)$, decreasing any coordinates in $S$ by zero or one to fit the original box gives a representative there. Indeed a better vector in the smaller box would remain better upon adding back the deleted bits. The same holds between two nested boxes of this form.

Let $`I_i=\{a,\ldots,m_i-a\}`$. For every $v\in R(S)$ at most $K$ entries lie in their respective $I_i$. Indeed the digit box with cap $a$ on those positions and zero elsewhere must map injectively into $aA$. A collision would give a nonzero relation that one can add or subtract from $v$ while staying in its box. One sign would increase the score.

For $i\notin S$ write

~~~math
             \Delta_i(S)=|R(S\cup\{i\})|-|R(S)|.
~~~

Hold all other digits fixed. Let $`B_0\subseteq\{0,\ldots,m\}`$ and $`B_1\subseteq\{0,\ldots,m+1\}`$ be the two sets of possible values at $i$. The deletion property gives

~~~math
  B_1\subseteq
    \{0:0\in B_0\}\ \cup
    \ \{j:1\le j\le m,\ j-1,j\in B_0\}\ \cup
    \ \{m+1:m\in B_0\}.
~~~

If $B_0$ is nonempty with $l$ consecutive runs, the right side has size $|B_0|-l+1_{0\in B_0}+1_{m\in B_0}$. If it is empty then $B_1$ is empty. In particular $|B_1|-|B_0|$ is at most zero unless **both** lines are full, when it is one.

Let $F_i(S)$ count the vectors of $R(S)$ with $i$ full at its current cap and digit in $I_i$. Each full line contributes $s$ such vectors at the lower cap and $s+1$ at the higher cap. We have proved

~~~math
       \Delta_i(S)\le \min\left\{
            \frac{F_i(S)}s,\ \frac{F_i(S\cup\{i\})}{s+1}\right\}.      \tag{3}
~~~

## Varying all the caps

Choose $S$ by including positions independently with probability $t$, and put $V(t)=\mathbb E_S|R(S)|$. Differentiating this finite polynomial by varying each inclusion probability separately gives

~~~math
     V'(t)=\sum_i\mathbb E_{S\setminus\{i\}}
                                   \Delta_i(S\setminus\{i\}).
~~~

Multiply (3) by $s+t=(1-t)s+t(s+1)$ and use the two estimates with the respective weights. Writing $F_S(v)$ for the number of full interior positions at the caps of $S$, we obtain

~~~math
             (s+t)V'(t)\le
                  \mathbb E_S\sum_{v\in R(S)}F_S(v).                 \tag{4}
~~~

To compare the right side to the original cap, delete bits on $S$ independently using the probability function $f$ with $f(0)=0$ and

~~~math
              f(j+1)-f(j)=1_{j\in I}/s
                                      \quad(0\le j\le m).
~~~

An interior digit goes to an interior digit and each exterior digit goes to an exterior digit. A full line stays full in the output. Indeed for every desired value on the line take that value at the source and keep the deletions in all the other coordinates unchanged. The resulting vector is a feasible deletion, which is enough for the representative property even if a specific deletion has probability zero. Thus $F_S(v)\le F(u)$ at every output $u$ of positive probability.

For fixed $S$ and $u\in R_m$, the total incoming mass from one unit at each source is at most

~~~math
       \prod_{i\in S}(1-f(u_i)+f(u_i+1))
                 =(1+1/s)^{\#\{i\in S:u_i\in I\}} .
~~~

Here one sums also over absent sources for the upper bound, as in the [one-vector deletion proof (5)](an-individual-upper-bound-by-deleting-one-bit-vector.md#choosing-the-deletion-probabilities). Expectations over $S$ now give

~~~math
      (s+t)V'(t)
          \le\sum_{u\in R_m} F(u)(1+t/s)^{\#\{i:u_i\in I\}}
          \le |R_m|(1+t/s)^K\,\mathbb E F(U).
~~~

Integrating from zero to one gives (1).

## Simultaneous exclusion of relations of any support size

Let $\Lambda$ be the integer kernel of the list. At a full position $i$ of $u$, there is no $v\in\Lambda$ with

~~~math
            w\cdot v>0,\qquad |v_i|\le m,\qquad
                0\le u_j+v_j\le m\quad(j\ne i).                      \tag{5}
~~~

Indeed one can choose a replacement for $u_i$ such that adding $v_i$ still stays in the box. Then adding $v$ improves that representative. Conversely if $i$ is not full then an improving vector for a missing value gives (5).

Consequently (2) bounds the expected number of interior positions admitting **any** witness (5), with no loss for its support size and without a prior choice of witnesses. This removes the reciprocal support weight in the [adaptive estimate (7)](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#a-test-using-integer-relations).

For the first $n$ powers of a multiplier of order at least $n$ modulo $p$, set $m=\lfloor n/\ln n\rfloor$. Under failure of uniform exponential growth there are inputs at every sufficiently large bit length with $g_m\to\ln2$ by the [pointwise consequence of maximal Abel growth](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#consequence-of-a-maximal-abel-average). On these inputs $\mathbb E F(U)=(1+o(1))D$ for **every** objective. Proving that some choice of objective forces $\mathbb E F(U)\le(1-c)D$ for a fixed $c>0$ on every input would settle the gap. Full lines through the same point allow one replacement at a time. They need not give a full box of simultaneous replacements.
