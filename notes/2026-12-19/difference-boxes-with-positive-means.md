# Difference boxes with positive means

## Statement

Let $k\ge1$ and $B\ge2$ be integers and $0<\eta,\epsilon\le1$. Take any jointly distributed phases $y_j$ for $0\le j<n$ and a set $A$ of sites satisfying

~~~math
                      \mathbb E\cos y_j\ge\eta\qquad(j\in A).
~~~

There is an integer $C=C(k,B,\eta,\epsilon)$ with the following property. Take any positive integer shifts $q_1,\ldots,q_k$, allowing repetitions, with $2kC\max_l q_l\le\epsilon n$. One can cover all but at most $\epsilon n$ sites of $A$ by disjoint boxes

~~~math
       \left\{i+\sum_{l=1}^k t_l q_l:\ t_l\in T_l\right\}
             \subseteq A,\qquad T_l\subseteq\{0,\ldots,C-1\},
                   \quad |T_l|=B .
~~~

Each box has $B^k$ distinct sites. For **every** choice of pairs $a_l<b_l$ in $T_l$ put $j=i+\sum_l a_lq_l$, $d_l=b_l-a_l$. Then

~~~math
 \boxed{\displaystyle
     \mathbb E\cos\left(\sum_{\omega\in\{0,1\}^k}(-1)^{|\omega|}
                     y_{j+\sum_l\omega_l d_lq_l}\right)
                 \ge \eta'=\tfrac12\eta^{2^k}.}                     \tag{1}
~~~

Thus the result applies eventually to any fixed number of shifts $q_l=o(n)$. If $|A|\ge\delta n$, taking $\epsilon=\delta\tau$ leaves at most a fraction $\tau$ of $A$ uncovered for any fixed $0<\tau<1$.

For phases of a common random character evaluated at the powers of $\alpha$, the character in (1) is evaluated at $\alpha^j F(\alpha)$, where

~~~math
             F(X)=\prod_{l=1}^k(1-X^{q_l d_l}),\qquad F(0)=1 .
~~~

The coefficient vector of $X^jF(X)$ has precisely the alternating signs in (1), with no cancellation. No independence of the phases is required.

## Thinning a full box

First take a full box in $A$ of side length $N$ in each coordinate, where $N\ge B$ and $k/N<\eta^{2^k}/2$. Label its sites by the coordinate tuples $t$ and write $f(t)=\exp(\mathrm i y_{i+\sum_l t_lq_l})$. For a fixed realization choose two values independently and uniformly in each coordinate, allowing coincidences, and denote the resulting corners by $t^\omega$. With $\mathcal C$ denoting complex conjugation, the box average satisfies

~~~math
       \mathbb E_{\rm pairs}\prod_{\omega\in\{0,1\}^k}
                  \mathcal C^{|\omega|} f(t^\omega)
                       \ge |\mathbb E_t f(t)|^{2^k}.
~~~

For one coordinate the left side is the squared modulus of the mean. For the induction fix the last two values $a,b$ and apply the preceding bound in $k-1$ coordinates to $f(t,a)\overline{f(t,b)}$. Averaging the lower bound and using convexity gives at least

~~~math
   \left|\mathbb E_t\mathbb E_{a,b}f(t,a)\overline{f(t,b)}\right|^{2^{k-1}}
     =\left(\mathbb E_t|\mathbb E_a f(t,a)|^2\right)^{2^{k-1}}
     \ge |\mathbb E_{t,a} f(t,a)|^{2^k}.
~~~

Taking real parts and averaging over the phases gives a lower bound $\eta^{2^k}$ by Jensen's inequality. A coincidence in any coordinate has probability at most $k/N$ and contributes at most one. Consequently some choice of distinct values in every coordinate satisfies (1). Reversing a pair only negates the alternating sum.

Now color each tuple of unordered pairs by whether (1) holds. For a sufficiently large side length $R=R(k,N)$ there is a subbox of side $N$ on which this color is constant. Indeed for $k=1$ this is finite graph Ramsey. Inductively restrict the first $k-1$ coordinates to the size $R'$ sufficient for them. Color each pair in the last coordinate by its full list of colors against the pairs in these restricted coordinates. There are at most $2^{(\binom{R'}{2})^{k-1}}$ lists, so finite graph Ramsey gives $N$ values on which that list is fixed. Apply induction to the common list. The graph fact itself follows by successively choosing a vertex and keeping a largest single-color class of its remaining neighbors. With $c$ colors and sufficiently many initial vertices one can do this $c(N-1)+1$ times, obtaining $N$ chosen vertices with the same forward color.

The preceding average rules out a constant bad color. Keeping any $B$ values in each coordinate of the resulting subbox proves the required thinning.

## Finding boxes with repeated or related shifts

Choose $L$ sufficiently large that any subset of density at least $\epsilon/2$ in $`\{0,\ldots,L-1\}^k`$ contains a full box of side $R$. Here is an elementary justification for any fixed density $\gamma>0$. In dimension one it suffices that $L\gamma\ge R$. In higher dimension choose $R$ independent uniform last coordinates. The expected density of the intersection of their slices is at least $\gamma^R$ by Jensen applied to the fiber densities. The probability of a repeated coordinate is at most $\binom R2/L$. For large enough $L$ there are therefore $R$ distinct coordinates whose intersection has density at least $\gamma^R/2$. Apply induction there.

To prevent coincidences choose integers $1\le r_l\le Q=(2L)^k+1$ so that

~~~math
           t\longmapsto \sum_l t_l r_l q_l
             \quad\text{is injective on }\{0,\ldots,L-1\}^k .
~~~

At step $l$ exclude every solution in $r_l$ of $\sum_{a\le l}e_a r_a q_a=0$ with $|e_a|<L$ and $e_l\ne0$. Each such tuple excludes at most one value since $q_l>0$, and there are fewer than $Q$ tuples. This also works when all the shifts coincide.

Set $C=LQ$ and $D=(L-1)\sum_l r_l q_l\le\epsilon n/2$. For any remaining set $A'\subseteq A$ with $|A'|>\epsilon n$, choose a base $i$ uniformly among $0,\ldots,n-1-D$. Each translated site lands in $A'$ with probability at least $(|A'|-D)/(n-D)\ge\epsilon/2$. Some translate therefore has the required density. Extract a side $R$ box and thin it as above, multiplying the chosen coordinate values by their respective $r_l$ to obtain $T_l$. Removing the resulting box and repeating gives the disjoint packing.

## The projection from all pair differences

For a box identify its coordinate space isometrically with $\bigotimes_l\mathbb R^{T_l}$ via its distinct sites. Let $v=\bigotimes_l(e_{a_l}-e_{b_l})$ be the coefficient vector in (1), extended by zero elsewhere, and $\widehat v=2^{-k/2}v$. The sum below runs over all boxes and all choices of unordered pairs in each box, oriented by increasing order. Then

~~~math
       P=B^{-k}\sum_v vv^{\mathsf T}
          = (2/B)^k\sum_v\widehat v\widehat v^{\mathsf T},
       \qquad P=P^{\mathsf T}=P^2,\qquad
                 0\preceq P\preceq\mathop{\mathrm{diag}}(\mathbf1_A).
~~~

Indeed in one coordinate the sum of $(e_a-e_b)(e_a-e_b)^{\mathsf T}$ over $a<b$ equals $B I-\mathbf1\mathbf1^{\mathsf T}$. On each box $P$ is the tensor product of the projections $I-\mathbf1\mathbf1^{\mathsf T}/B$, and the boxes are disjoint. Equivalently its restriction to a box is $(B-1)^k$ times the uniform average of $\widehat v\widehat v^{\mathsf T}$ in that box. Its diagonal equals $(1-1/B)^k$ on every covered site and zero elsewhere. In particular

~~~math
      \mathop{\mathrm{tr}}\big(\mathop{\mathrm{diag}}(\mathbf1_A)-P\big)
                           \le\epsilon n+(k/B)|A|.
~~~
