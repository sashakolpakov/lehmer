# Quadratic entropy loss for integer sums and short shifts at every small modulus

Consider two ordinary binary starting words in the [middle change experiment](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test). We bound how many residue vectors can occur as common changes. At small moduli this gives shorter polynomial multipliers than using the exceptional set of the [integer projection theorem](exact-integer-digits-on-all-but-a-fixed-small-set-of-powers.md) directly. It also applies to composite moduli.

We use the sharp Boolean cube sumset inequality and also give an elementary coupling argument for the order of the bound. This removes the square root from the earlier log loss comparison for the integer box.

## Sums of different binary families

Take nonempty $`F_1,\ldots,F_L\subseteq\{0,1\}^k`$. Put $D_j=k\ln2-\ln|F_j|$. With ordinary integer addition,

~~~math
  \boxed{\displaystyle
      k-\log_{L+1}|F_1+\cdots+F_L|
                  \ \le\ \frac{C}{L}\sum_{j=1}^L D_j .}              \tag{1}
~~~

Here and below $C$ denotes an absolute constant. The sharp value in (1) is $1/\ln2$. This is the Boolean case of [Gonçalves and Radchenko, Corollary 2](https://arxiv.org/pdf/2607.01458#page=2), who credit the Boolean result to Hajela and Seymour and to Landau, Logan and Shepp. Indeed their bound is

~~~math
          |F_1+\cdots+F_L|\ge
                \left(\prod_j |F_j|\right)^{\ln(L+1)/(L\ln2)} .
~~~

We use this for the explicit constant in the residue estimate. The following direct argument gives (1) with an absolute constant and constructs a coupling retaining the uniform marginal on every family. The order of dependence on the deficits cannot improve in general. If each row has the same $s$ coordinates fixed and is otherwise unrestricted, the left side is $s$ and the mean deficit is $s\ln2$.

### Coupling one column

Suppose $L$ bits have prescribed probabilities $p_j$ of being one. Set $v=L^{-1}\sum_j(p_j-1/2)^2$. We can give the bits a joint distribution so that the sum $S$ has entropy

~~~math
                    \mathsf H(S)\ge (1-Cv)\ln(L+1).                  \tag{2}
~~~

First suppose there are $g$ bits and all probabilities lie within $1/32$ of $1/2$. Let $\delta$ be their mean minus $1/2$. For the number of ones prescribe

~~~math
      w_s=\frac{1+c(2s/g-1)}{g+1}\quad(0\le s\le g),\qquad
                         c=\frac{6g\delta}{g+2}.
~~~

This is a probability law of mean $g(1/2+\delta)$ since the variance of the uniform count is $g(g+2)/12$. It has entropy at least $\ln(g+1)-c^2$ by $\ln(1+x)\le x$ applied in the relative entropy to the uniform count. Also $|c|\le3/16$.

To meet the individual probabilities, choose an ordering of the bits independently of the count, and put ones on the first $s$ bits. The vector of probabilities in rank order is $r_i=\sum_{s\ge i}w_s$ for $1\le i\le g$. Its mean is $\bar p=1/2+\delta$ and consecutive gaps are at least $1/(2(g+1))$. For $1\le m<g$,

~~~math
     \sum_{i=1}^m(r_i-\bar p)
         =\frac1g\sum_{i\le m\lt j}(r_i-r_j)
         \ge\frac{m(g-m)}{4(g+1)}
         \ge\frac{\min(m,g-m)}{16}.
~~~

Any $m$ prescribed probabilities sum to at most $m\bar p+\min(m,g-m)/16$, by the individual bounds and the corresponding estimate on the complement. Thus the prescribed vector lies in the convex hull of permutations of $r$. Indeed for any linear functional, sort its coefficients in decreasing order. The partial sum inequalities and summation by parts bound its value on the prescribed vector by its value on the correspondingly ordered $r$. Separation proves the claim. A random permutation from the convex combination realizes the marginals. This also works for $g=1$, when only the mean is needed.

In general keep the $g$ bits within $1/32$ of $1/2$ and sample the rest independently of those kept. We have $L-g\le 1024Lv$. If $g<L/2$, use the trivial lower bound zero in (2) with a sufficiently large constant. Otherwise apply the preceding coupling to the kept bits. Adding independent bits cannot decrease entropy. We have

~~~math
        \ln\frac{L+1}{g+1}\le 2(L-g)/L,\qquad
           c^2\le36\delta^2\le72v .
~~~

This proves (2), since $\ln(L+1)\ge\ln2$.

### Coupling whole rows

Generate columns in order. Given all previous columns, let $p_j$ be the conditional probability of a one under the uniform law on $F_j$ given the prefix of that row alone. Use (2) at this column. Induction gives each row its required uniform law. By the chain rule for each row and the binary entropy inequality $\ln2-\mathcal H(p)\ge2(p-1/2)^2$, the sum over columns of $\mathbb E v$ is at most $\sum_j D_j/(2L)$. In the entropy chain rule for the column sums, condition further on the full earlier columns. Summing (2) then proves (1) by bounding entropy by log support.

## Residue vectors from the same two starting words

Use the [finite experiment](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test) with $N=k\lceil\log_2 k\rceil^2$, gaps $k$ and $b=h_N/N$. The middle reading is $C(z)=\sum_{i=0}^{k-1}z_i x^i$. For a pair of independent fair outside words let $S_m$ be the integer vectors in $[-m+1,m-1]^k$ whose readings can be added to **both** outside sums by replacing their bits. No labels are required here.

**Theorem.** For all large $k$, with probability at least $1-\exp(-c k/\ln^6 k)$ the two starting words satisfy simultaneously for every integer $2\le m\le 1/b$

~~~math
        \boxed{\displaystyle
             \log_m|\{z\bmod m:z\in S_m\}|
                          \ge k-C m k b .}                            \tag{3}
~~~

More precisely, for each fixed $0<\epsilon\le1$ the lower bound can be taken to be

~~~math
             k\left(1-\frac{(4(m-1)+\epsilon)b}{\ln 2}\right)        \tag{3a}
~~~

with the probability constant depending on $\epsilon$. In particular if $b\to0$ and $m\sim c_0/b$ with $0<c_0<(\ln2)/4$, the dimension in base $m$ is at least $(1-4c_0/\ln2-o(1))k$. This counts residues for the same pair even at a fixed fraction of the reciprocal scale.

Each requested vector counted here is realized by one pair of binary replacements. Reduction is coordinatewise in the middle. The theorem applies before making any assumption on growth.

### Selecting large families with high probability

For $L=m-1$ color all outside sites independently and uniformly with $L$ colors. In each color take an auxiliary uniform middle word $V_j$ independent of the outside data. Let $A_j,B_j$ be the outside readings on the sites of that color. Observe

~~~math
                         T_j=(A_j+C(V_j),B_j+C(V_j)).
~~~

For a fixed coloring let $F_j$ be the possible middle words given the observation, allowing arbitrary replacements of the two subwords of color $j$. All vectors in

~~~math
                         \sum_{j=1}^L V_j-\sum_{j=1}^L F_j
~~~

belong to $S_m$ by disjointness. Their coordinates are in intervals of $m$ consecutive integers fixed by the $V_j$. Thus reduction modulo $m$ is injective on this translated sumset. By (1) it suffices to obtain $D_j\le C Lkb$ for all the colors.

Here are the probability details. At a given coloring the information about $V_j$ is at most

~~~math
       U_j=\mathsf H(A_j+C(V_j))-\mathsf H(A_j)
                    +\mathsf H(B_j+C(V_j))-\mathsf H(B_j) .
~~~

The [thinning calculation following (4)](approximating-a-growing-integer-box-by-common-binary-changes.md#each-color-can-use-the-entire-middle) gives $\mathbb E U_j\le4Lkb$ over the colors. Recoloring one position changes $U_j$ by at most $\ln2$ since a single added bit increases each affected entropy by between zero and $\ln2$. For $t=\epsilon kb/5$, bounded differences gives $U_j\le4Lkb+t$ except with probability at most $\exp(-c t^2/N)$.

At fixed colors write $\iota_X=-\ln\Pr(X=X_{\rm sampled})$ for the information at the realized value. Each of $A_j,B_j,T_j$ is a sum of at most $2N+k$ independent fair bits times elements of an abelian group. By the [binary information tails](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md), their informations are within $t$ of their respective entropies except with probability at most $6\exp(-c t^2/N)$. Bayes' formula on these good samples gives

~~~math
     -\ln\Pr(V_j=V_{j,\rm sampled}\mid T_j)
        = k\ln2+\iota_{A_j}+\iota_{B_j}-\iota_{T_j}
        \ge k\ln2-U_j-3t .
~~~

The probability of a good sample with $|F_j|<\exp(k\ln2-U_j-4t)$ is at most $e^{-t}$ by summing the posterior probabilities at each observation. This proves the required deficit bound. Since middle sums are injective, $b\ge k\ln2/N$ and $1/b=O(\ln^2 k)$. Thus $t^2/N\gg_\epsilon k/\ln^6 k$. Take a union bound over colors and moduli. The resulting deficits satisfy $D_j\le4Lkb+5t$. Applying the sharp form of (1) and forgetting the colors and auxiliary rows gives (3a), and using the elementary form gives (3).

## Lifting the short multipliers to prime powers

Now use the sequence of [reductions at the actual degree](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths) forced by failure of uniform growth, with $b\to0$. Write $\mathcal O=\mathbb Z[\alpha]$ where the minimal polynomial $P$ has degree $k$. A vector $z$ in (3) represents $\sum_i z_i\alpha^i$ in this order. For $m\le1/b$ every equality of this reading with either outside increase lifts from the prime cycle. Indeed clear the negative powers and bound the absolute norm if nonzero by

~~~math
                   (N+km)^k M(P)^{N+2k}< p
~~~

eventually. Vanishing upon reduction forces divisibility of that norm by $p$. Write $D_m\subset\mathcal O$ for these readings, including zero.

Fix any prime $\ell$ with $\ell b$ sufficiently small. By (3) and the power basis the integer

~~~math
       j=\left\lceil k-\log_\ell|D_\ell\bmod\ell\mathcal O|\right\rceil
                       \ll \ell k b
~~~

is less than $k/2$. Apply the [seven-term covering theorem (1)](short-polynomial-filters-for-exact-changes-modulo-a-prime.md#the-finite-statement). It provides a monic polynomial $B$ of degree at most $2j$ and seven fixed polynomial multipliers $F_i$ of degree at most $2j$, including $F_1=1$, such that

~~~math
          \mathcal Y=\sum_{i=1}^7 F_i(\alpha)(D_\ell-D_\ell)
              \quad\text{maps onto at least }(B)\bmod\ell .
~~~

Here and below we take integer lifts of the multiplier coefficients and a monic lift of $B$. The assertion means every target in the indicated ideal is attained. We can now use the same seven terms at every higher power.

**Prime power conclusion.** For each integer $a\ge1$, modulo $\ell^a\mathcal O$,

~~~math
           \boxed{\displaystyle
        (B^a)\ \subseteq
                 \ \sum_{s=0}^{a-1}\ell^s B^{a-1-s}\mathcal Y .}         \tag{4}
~~~

All polynomials are evaluated at $\alpha$. This uses $7a$ differences with fixed multipliers of degrees at most $2aj$. The ideal on the left has index at most $\ell^{2a^2 j}$ because monic division by $B^a$ leaves at most $2aj$ coefficients modulo $\ell^a$.

To see (4), start with a target $B^a u_0$. At step $s$ the remainder is $\ell^s B^{a-s}u_s$. Pick $Y_s\in\mathcal Y$ with $Bu_s-Y_s=\ell u_{s+1}$ in $\mathcal O$. Subtract $\ell^s B^{a-1-s}Y_s$. The final remainder is a multiple of $\ell^a$. No division by a nonunit modulo $\ell$ was used.

### The exact obstruction with additional shifts

Let $\mathfrak a_\ell$ be the integral ideal generated by $D_\ell$. A further **at most $2aj$ fixed shifts with variable scalar coefficients** cover the whole image of $\mathfrak a_\ell$ modulo $\ell^a$. Indeed (4) places $(B^a)$ inside that image. Mod out also by $(B^a)$. The remaining image is generated as an additive group by the images of

~~~math
                \alpha^i d,\qquad d\in D_\ell,\quad 0\le i\lt a\deg B,
~~~

by monic division. The ambient additive group is a quotient of $(\mathbb Z/\ell^a)^{a\deg B}$. Any subgroup of it needs at most $a\deg B$ generators. For a direct proof, in a finite abelian $\ell$-group $H$, the dimensions of $H/\ell H$ and $H[\ell]$ agree by counting the kernel and image of multiplication by $\ell$. The latter dimension for a subgroup is bounded by that for the ambient group. Select generators from the displayed list by choosing a basis modulo $\ell H$. Those choices generate $H$ since repeated substitution leaves a multiple of $\ell^a$. Match the quotient by those scalar combinations and apply (4) to the remainder.

For any finite collection of distinct prime powers with the stated smallness condition at each prime, combine the resulting lists with the integer Chinese remainder idempotents. This reaches the product of the indicated ideal images modulo the product of the prime powers. The maximum polynomial degree is unchanged from the maximum of the separate bounds. The number of terms adds.

There is also **one bound on the product of all the exact residual indices**. The ideals $\mathfrak a_\ell$ contain the ideal generated by $D_2$ since $S_2\subseteq S_\ell$. This last ideal contains the label-preserving ideal in the [integral index estimate (7)](the-common-index-of-all-matched-middle-changes.md#changes-from-two-starting-words). Thus the product of the indices of the images of $\mathfrak a_\ell$ at any distinct prime powers divides the index of that single label-preserving ideal, by the Chinese remainder theorem. This comparison holds simultaneously on the high-probability events of (3) and that estimate.

### What lifts to ordinary words

Each difference used here is a difference of two changes from the same starting pair. Subtracting the two replacements gives outside coefficients in $`\{-1,0,1\}`$ on both sides, exactly matching an integer middle polynomial of height at most $2(\ell-1)$. Since zero is available, this applies to the extra shifts too. Each polynomial multiplier then shifts and adds these equalities. For $a\ell b=o(1)$ the degree bound $2aj=o(k)$ keeps both gaps of length at least $k-o(k)$.

The price of (4) and of the extra shifts is that the resulting coefficients need not be binary. Bound (3) concerns actual binary replacements. The lift only guarantees integer combinations of their differences. We do not yet have a uniform obstruction for the binary experiment.
