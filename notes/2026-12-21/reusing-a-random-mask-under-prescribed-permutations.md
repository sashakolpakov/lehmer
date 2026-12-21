# Reusing a random mask under prescribed permutations

## A bound with dependent readings

Use either of the [two settings for independent masks](independent-masks-on-the-same-binary-word.md#how-many-observations-suffice). The positions form a set $I\subseteq[0,n)$ of size $m$. At a nontorsion algebraic unit take $\sigma=\ln M(x)\to0$. At an $n$-bit prime take $x$ of order at least $n$ and $0<\sigma\le\gamma$ tending to zero, with $\gamma$ the local cutoff defined there. Binary equalities preserved under reduction can also be treated at the unit.

Take $k$ prescribed permutations $\pi_1,\ldots,\pi_k$ of $I$ such that for each $i$ the $k$ values $\pi_j(i)$ are distinct. For example use any $k$ distinct cyclic shifts in an ordering of $I$. Draw $b$ independent masks of length $m$, each with independent bits of inclusion probabilities in $[\eta,1-\eta]$, $0<\eta\le1/2$. Apply **all** the permutations to **each** mask. For the same binary input $X$ in all readings we get

~~~math
       Y_{aj}=\sum_{i\in I} X_i A_{a,\pi_j(i)} x^i,
               \qquad 1\le a\le b,\quad 1\le j\le k .
~~~

The masks $A$ are revealed and independent of $(X,Z)$, with any finite side information $Z$. Write $q=bk$. Suppose

~~~math
                k^2\sigma=o(\eta).
~~~

For each fixed $0\le\alpha\le1$ with $\alpha\ln2<\liminf q\sigma$ there is $c>0$ depending only on the strict margin such that

~~~math
 \boxed{\displaystyle
     \mathsf H(Y\mid A,Z)\ge \alpha\mathsf H(X\mid Z)
                                  -m\exp(-c b\eta).}                 \tag{1}
~~~

This holds for Shannon entropy and for minus the log mean conditional collision probability. It is uniform over prescribed permutations, with no independence requirement for the $k$ readings from one mask. If $\liminf q\sigma>\ln3$, except with probability $O(e^{-c b\eta})$ one can remove at most $m e^{-c b\eta}$ positions and obtain injectivity on all remaining binary inputs. In particular this gives exact injectivity when $\ln m\le c' b\eta$ for sufficiently small $c'>0$.

For any fixed margin $\delta>0$ in $q\sigma\ge\alpha\ln2+\delta$, (1) still holds if $b\eta\to\infty$ and $k^2\sigma\le c_\delta\eta$ for a sufficiently small constant $c_\delta>0$. Likewise for the deletion statement with $q\sigma\ge\ln3+\delta$. In particular with fair masks, take $k$ of order $\sigma^{-1/2}$ with a sufficiently small leading constant, provided $m\ge k$. Only $O_\delta(\sigma^{-1/2})$ independent masks then suffice for vanishing relative posterior entropy. The number of output readings is still of order $1/\sigma$.

## A set of possible local patterns

We use the [pressure bound on every set of positions](independent-masks-on-the-same-binary-word.md#a-pressure-bound-on-every-set-of-positions). For a Haar character $U$ of the additive group of readings, every $J\subseteq I$ and arbitrary phases $\omega_i$ of modulus one,

~~~math
       \ln\mathbb E\exp\left(
         \sigma\sum_{i\in J}\Re(\omega_i e(U(x^i)))\right)
                   \le o(1)\sigma |J|,\qquad e(y)=e^{2\pi\mathrm i y}. \tag{2}
~~~

Indeed rotations can be dropped by taking absolute values after Fourier expansion.

Let $`v\in\{-1,0,1\}^I`$ be a difference of two words. At each mask index $l$ put $i_j(l)=\pi_j^{-1}(l)$ and $v(l)=(v_{i_j(l)})_{j=1}^k$. Use $k$ independent Haar characters $U_j$ and write

~~~math
  \chi_l(a)=e\left(\sum_{j=1}^k a_j U_j(x^{i_j(l)})\right),
   \qquad w_l(a)=|1-\eta+\eta\chi_l(a)|.
~~~

For a set $T$ of distinct indices $l$ labeled with patterns $a(l)$ define

~~~math
                 G(T)=-\ln\mathbb E\prod_{l\in T}w_l(a(l)).
~~~

The full labeling by $v(l)$ gives $G_v$. For one random mask the probability that all $k$ readings of $v$ vanish is at most $e^{-G_v}$, by Fourier inversion in the product group, independence of the mask bits and the inequality $|1-p+p\chi|\le |1-\eta+\eta\chi|$ for $\eta\le p\le1-\eta$. For all masks the probability is at most $e^{-bG_v}$.

Starting with $T$ empty, adjoin a labeled index from $v$ whenever this increases $G$ by at least $\epsilon\eta$, for a sufficiently small fixed $\epsilon>0$. Resolve ties in fixed order. This stops with $G_v\ge G(T)\ge\epsilon\eta|T|$. All labels are prescribed on $T$. Outside $T$ allow exactly those patterns $a$ that increase $G$ by less than $\epsilon\eta$ upon insertion there. These allowed sets depend only on the terminal labeled $T$, and contain $v(l)$.

Let $\nu$ be the probability law with density $e^{G(T)}\prod_{l\in T}w_l(a(l))$ relative to product Haar. Its relative entropy is at most $G(T)$. Every allowed pattern outside $T$ satisfies

~~~math
    \mathbb E_\nu (1-\Re\chi_l(a))\le 2\epsilon ,
~~~

since $1-w_l(a)\ge(\eta/2)(1-\Re\chi_l(a))$ and $\mathbb E_\nu w_l(a)> e^{-\epsilon\eta}$.

## Charging the distinct coordinates

For fixed $T$ consider a family of compatible differences, meaning that their labels belong to the allowed sets and match on $T$. We will use either all such differences, with alphabet size $d_0=3$, or only differences from a fixed binary word, with at most $d_0=2$ possibilities per coordinate. Let $A_l$ be the projection of the family to the positions $i_1(l),\ldots,i_k(l)$. Empty families can be ignored.

Say that $j$ is a branch at $l$ if two patterns in $A_l$ agree in all preceding coordinates but differ in coordinate $j$. Write $r_l$ for the number of branches. There are no branches on $T$. Projection to just the branches is injective on $A_l$, by the first differing coordinate of any pair. Thus $|A_l|\le d_0^{r_l}$. For each branch choose one witnessing pair $a,a'$. Then

~~~math
    \mathbb E_\nu\Re\chi_l(a-a')\ge 1-8\epsilon
~~~

by the triangle inequality in $L^2$. Its first nonzero coefficient is at $j$ and is one of $\pm1,\pm2$.

Condition coordinates in the order $k,k-1,\ldots,1$. For fixed $j$ each chosen difference beginning at $j$ is a rotation, depending only on the higher coordinates, of a character of $U_j$ at $x^{i_j(l)}$ or $2x^{i_j(l)}$, up to conjugation. Square each character with coefficient of magnitude one, and conjugate as needed to make every leading coefficient two. The expected real part is still at least $1-32\epsilon$, since $|1-z^2|\le2|1-z|$ on the circle.

At each $j$ these sites are distinct by the permutation property. The reference law of $2U_j$ is Haar, since we work on a torus or at an odd prime. Apply the conditional relative entropy inequality using (2) with the appropriate rotations, average over the higher coordinates, and sum the resulting bounds by the chain rule. We obtain

~~~math
           G(T)\ge(1-32\epsilon-o(1))\sigma\sum_l r_l .              \tag{3}
~~~

Every input position occurs in exactly $k$ of the projections, since the permutations take distinct values there. Apply the entropy covering inequality to a uniform member of the compatible family $\mathcal V$. In detail, order all input coordinates, expand the entropy of each projection in that order, and bound each term below by conditioning on all earlier coordinates. Then

~~~math
      k\ln|\mathcal V|\le\sum_l\ln|A_l|
                         \le(\ln d_0)\sum_l r_l .                   \tag{4}
~~~

In (3)–(4) we may add the zero pattern to each $A_l$ off $T$ before defining branches, since it is always allowed and fits both alphabets. Thus each nonzero pattern off $T$ costs at least one branch. The first permutation alone sees every position, so every compatible difference satisfies

~~~math
      |\mathop{\mathrm{supp}}v|\le |T|+\sum_l r_l
                                    \ll G(T)/\sigma .               \tag{5}
~~~

## Counting labels and competitors

Write $D_j(T)=\exp((\ln j)G(T)/((1-32\epsilon-o(1))k\sigma))$ for $j=2,3$. The error is uniform by (2). By (4), for any fixed word there are at most $D_2(T)$ compatible competitors. The same bound holds when the second word is fixed. There are at most $D_3(T)$ compatible signed differences altogether.

If $\beta<\liminf q\sigma$ is fixed and nonnegative, choose $\epsilon>0$ sufficiently small depending on the margin. Then

~~~math
 \sum_T\exp\left(\frac{\beta G(T)}{(1-32\epsilon-o(1))k\sigma}
                              - b G(T)\right)
              \le (1+e^{-c b\eta})^m .                               \tag{6}
~~~

Indeed the exponent is at most $-c_1 bG(T)\le-c_1 b\epsilon\eta |T|$, and at each retained index there are at most $3^k$ patterns. Since $b\eta/k=(q\sigma)\eta/(k^2\sigma)\to\infty$, these labels are paid for by half the saving. Sum over subsets of $I$. The same argument permits adding $c_2 b G(T)$ in the exponent, with $c_2$ sufficiently small.

For the stated variant assume $q\sigma\ge\beta+\delta$. We may choose $\epsilon,c_1,c_2$ depending only on $\delta$ for the applications $0\le\beta\le\ln3$. It suffices to have $k\ln3\le c_1\epsilon b\eta/4$. This follows from $b\eta/k\ge\delta/c_\delta$ by choosing $c_\delta$ small. The variant also has $\sigma/\eta\to0$ if $k$ tends to infinity. If $k$ remains bounded then $\sigma/\eta=O_\delta(1)$ suffices for (5), directly from $|T|\le G(T)/(\epsilon\eta)$.

## Entropy and exact injectivity

Fix an input law $\nu$, and write $\nu_A$ for its output law given the masks. For each possible terminal labeling $T$ group pairs $(u,v)$ of binary words for which the difference $u-v$ yields $T$. This is a bipartite graph of maximum degree at most $D_2(T)$ on each side. Summing first at each fixed $v$ by concavity gives

~~~math
 \begin{aligned}
  \mathbb E_{A,X}\frac{\nu_A(Y(X))}{\nu(X)^\alpha}
     &\le\sum_T e^{-bG(T)}
           \sum_{(u,v)\ {\rm grouped\ at}\ T,\ \nu(u)>0}
                               \nu(u)^{1-\alpha}\nu(v)
     \\ &\le\sum_T e^{-bG(T)}D_2(T)^\alpha .
 \end{aligned}
~~~

Use (6) with $\beta=\alpha\ln2$ and Jensen to get (1). For collision entropy write $K(\nu)=\sum_u\nu(u)^2$. The sum of $\nu(u)\nu(v)$ over the same pairs is at most both one and $D_2(T)K(\nu)$, by using $2xy\le x^2+y^2$. Interpolating gives

~~~math
      \mathbb E_A K(\nu_A)\le K(\nu)^\alpha
                               \sum_T e^{-bG(T)}D_2(T)^\alpha .
~~~

Again apply (6). Condition first on $Z$ and average, using concavity of the power $\alpha$ for the collision bound. The corresponding inequalities hold for the entropy at a fixed realization of the masks with extra subtractive error $u>0$ and exceptional probability at most $e^{-u}$, by Markov applied to these expectations before taking logarithms.

For $\liminf q\sigma>\ln3$ use (6) with $\beta=\ln3$ and the allowed extra term $c_2 bG(T)$. By (5) the expected sum of $`\exp(c_3 b\sigma|\mathop{\mathrm{supp}}v|)`$ over surviving signed differences is at most $(1+e^{-c b\eta})^m$ for small enough $c_3>0$. The zero difference contributes one. For $a=m e^{-c b\eta/2}$ the probability of any nonzero survivor on at least $a$ sites is bounded by

~~~math
  \exp(-c_3 b\sigma a)\big(\exp(m e^{-c b\eta})-1\big)
       \ll (b\sigma)^{-1}e^{-c b\eta/2}
       \ll e^{-c' b\eta}.
~~~

Indeed $b\sigma\gg1/k$ and $k=O(b\eta)$, so the prefactor and the extra exponential in $a e^{-c b\eta/2}$ are absorbed. Delete the support of a largest surviving difference. A nonzero survivor on the remaining positions could be added to it on disjoint support, contradicting maximality. This proves the deletion claim. Replacing $D_3$ by $D_2$ gives the same maximum distance estimate from one prescribed word when $\liminf q\sigma>\ln2$.

For $I=[0,n)$ and independent fair input bits at a unit, assume $d\ln(2n)=o(nH)$ where $d$ is the degree and $H=\sigma$. If $qH\to\rho\in(0,\infty)$, then Shannon entropy, collision entropy and log support of the outputs at a typical mask realization are all

~~~math
                      n\min(\ln2,\rho)+o(n).
~~~

Indeed take $\alpha$ up to the permitted endpoint in (1) and use the fixed-realization bound. The upper bound follows from the input size and the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) of at most $\exp(nH+O(d\ln(2n)))$ possibilities for each separate reading. Thus this reuse saves independent randomness at the same leading rate. Recovering a positive rate from a bounded number of readings would still require a uniform lower bound on $H$.
