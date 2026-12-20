# Sparse Shannon entropy in every set of prime cycle powers

Fix any positive constant $\lambda$, however small. On a set of $m$ powers, independent digits of mean $\lambda\sigma$ give entropy at least $(1-o(1))m\sigma$ at the local scale $\sigma$ below. When $m\sigma\to\infty$ the same holds for the sum of a uniform set of $\lfloor\lambda m\sigma\rfloor$ distinct powers. The randomness here includes the **positions** of the occupied sites.

## Statement

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. With $P_\alpha$ the minimal polynomial, use the [local cutoff](the-critical-fractional-moment-bound-inside-every-set-of-powers.md#the-estimate-in-a-prime-cycle)

~~~math
 \gamma=\min\big(\{1/100\}\cup
 \{\ln M(\alpha):\ \alpha\text{ a nontorsion algebraic unit},
 \ \deg\alpha\le n/20,\ P_\alpha(x)=0\bmod p\}\big).
~~~

Take any $0<\sigma\le\gamma$ tending to zero and any nonempty $I\subseteq[0,n)\cap\mathbb Z$, $m=|I|$. All entropies $\mathsf H$ are in nats. For independent digits $D_i$ all Bernoulli or all Poisson of mean $q=\lambda\sigma$,

~~~math
    \boxed{\displaystyle
    \mathsf H\left(\sum_{i\in I} D_i x^i\right)\ge(1-o(1))m\sigma .}    \tag{1}
~~~

There is no lower bound on $m\sigma$ in (1). If $m\sigma\to\infty$ and $k/(m\sigma)\to\lambda>0$, then for a uniform $k$-subset $J$ of $I$,

~~~math
    \boxed{\displaystyle
    \mathsf H\left(\sum_{i\in J} x^i\right)\ge(1-o(1))m\sigma .}       \tag{2}
~~~

One may also draw the $k$ sites independently with replacement, adding the corresponding powers with multiplicity. In (2) one may reveal a uniform part of the sample, provided the number left unrevealed is still asymptotic to a positive constant times $m\sigma$. All the estimates are uniform in the choice of $I$.

## Every set of powers at a unit

Let $\beta$ run through nontorsion algebraic units with $H=\ln M(\beta)\to0$. Take any $0<\sigma\le H$. We first prove (1) with $\beta$ in place of $x$ for **all** finite nonempty sets $I$ of integers.

Use independent Poisson digits of mean $\lambda H/2$ and let $f(A)$ be the entropy of the sum on a finite set $A$. The function is invariant under translations of $A$, increasing and submodular. Indeed the increment from a new site equals the mutual information of its digit with the new total. Adding independent noise can only reduce this information.

Translate $I$ to have minimum zero and let $w=\max I$. For $N$ large, intersect the $N+w$ translates meeting $[0,N)$ with that interval. Each site is covered $m$ times. Each intersection costs at least the sum of the increments on its sites in the full left-to-right order, by submodularity, and at most $f(I)$. Thus

~~~math
                 (N+w) f(I)\ge m f([0,N)).
~~~

Choose $N$ along the sequence with $w=o(N)$. The [sparse Poisson entropy theorem](sparse-poisson-digits-carry-the-full-entropy.md#statement) gives $f([0,N))\ge(1-o(1))NH$, hence $f(I)\ge(1-o(1))mH$.

Take $l=\lfloor H/\sigma\rfloor$. Adding $l$ independent readings with Poisson digits of mean $q=\lambda\sigma$ gives a reading of mean digit $lq\ge\lambda H/2$, hence of entropy at least $f(I)$ by independent addition. Its entropy is at most $l$ times that of one reading. Since $l\le H/\sigma$, this proves the desired estimate.

In any abelian group, changing between Poisson and Bernoulli digits of mean $q$ costs $O(mq^2\ln(1/q))$ in entropy. Couple a Poisson digit $D$ to $\mathbf1_{D\ge1}$ and promote a suitable fraction of zeros independently to ones to get a Bernoulli digit $B$ of mean $q$. Then $\mathbb E|D-B|=O(q^2)$. The entropy of the magnitude is $O(q^2\ln(1/q))$ by the geometric maximum entropy bound at fixed mean, and the sign costs at most $\Pr(D\ne B)\ln2$. The vector of differences suffices to pass between the two readings. This proves both versions at the unit.

## Prime fibers with a low binary count

Let $\rho$ be the minimum, over nonempty $A\subseteq[0,n)\cap\mathbb Z$, of the log number of binary readings at $x$ divided by $|A|$. First suppose $\rho\le\sigma^{1/4}$. The [common lift](a-common-lift-from-a-single-sparse-binary-count.md#statement) gives a nontorsion unit $\beta$ of degree at most $n/20$ reducing to $x$, with

~~~math
         \sigma\le\gamma\le H=\ln M(\beta)\le\rho+\epsilon,
         \qquad \epsilon\le \exp(-c\ln(1/\rho)/\rho)=o(\sigma).
~~~

The upper bound on $H$ follows by applying (2) there to a minimizing set. In every prime fiber on $I$ there are at most $\exp(\epsilon m)$ different unit readings of binary words, by [the projection argument](a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection). Thus reduction loses at most $\epsilon m=o(m\sigma)$ of the Bernoulli entropy. This proves (1) in this case, including the Poisson assertion by the coupling above.

## When every set has many binary readings

Suppose $\rho>\sigma^{1/4}$. We show in fact that the ratio of the left side of (1) to $m\sigma$ tends to infinity. Put $\delta=\sigma^{1/3}$. Every nonempty subset of $I$ contains a dissociated subset of relative size at least $\delta$ for sufficiently small $\sigma$. Indeed the [binary Sauer bound](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support) would otherwise give log support per site at most $\delta\ln(\mathrm e/\delta)<\rho$.

Write $Z_I(z)$ for the sum of $`z^{|\mathop{\mathrm{supp}}v|}`$ over all signed words $`v\in\{-1,0,1\}^I`$ reading zero. Removing a largest dissociated subset repeatedly yields blocks $A_j$ with $|A_j|\le m(1-\delta)^j$, starting at $j=0$. The [dissociated cosine estimate and Hölder inequality](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#when-all-masks-already-have-large-support) give

~~~math
       \ln Z_I(z)\le 4z^2\Big(\sum_j\sqrt{|A_j|}\Big)^2
                     \ll mz^2/\delta^2,\qquad 0\le z\le1/2 .        \tag{3}
~~~

To exploit sparsity, use a second Bernoulli law of much smaller density. Write $\pi_b$ for the product law of parameter $b$ and $S(u)$ for the reading of a word. For $U\sim\pi_q$ and any $0<b<1$, put

~~~math
        F(u)=\sum_{w:S(w)=S(u)}\sqrt{\pi_b(w)/\pi_b(u)} .
~~~

On each fiber the numbers $1/F(u)$ form a probability law. Nonnegativity of conditional relative entropy and then Jensen's inequality give

~~~math
 \begin{aligned}
  \mathsf H(U\mid S(U))
      &\le\mathbb E_{\pi_q}\ln F
       \le D(\pi_q\Vert\pi_b)+\ln\mathbb E_{\pi_b} F,
  \\ \mathbb E_{\pi_b} F
      &=\sum_{u,w:S(u)=S(w)}\sqrt{\pi_b(u)\pi_b(w)}
        =Z_I(\sqrt{b(1-b)}).
 \end{aligned}
~~~

The last equality groups pairs by their signed difference. Each zero coordinate contributes $b+(1-b)=1$.

Take $b=\sigma^{11/6}$. By (3) the last log count is $O(m\sigma^{7/6})$. Since $b<q$ eventually, the relative entropy is at most $mq\ln(q/b)$. Subtracting the two costs from $\mathsf H(U)\ge mq\ln(1/q)$ gives

~~~math
      \mathsf H(S(U))\ge mq\ln(b/q^2)-O(m\sigma^{7/6})
                =mq\big(\tfrac16\ln(1/\sigma)-O_\lambda(1)\big).
~~~

This proves (1).

## A prescribed number of occupied sites

Write $h_j$ for the entropy of the sum of $j$ uniform sites of $I$, sampled without replacement. If $0\le j\le k=o(m)$, let $U,V$ be uniform disjoint subsets of sizes $j,k-j$. Conditioning the total on $V$ shows that

~~~math
      h_k\ge h_j-\mathsf I(U;V),\qquad
      \mathsf I(U;V)=\ln\frac{\binom mj}{\binom{m-k+j}j}
                         =O(k^2/m).
~~~

For any $0\le j\le m$ partition a random ordered sample into groups of size $k$ and one possible shorter group. Subadditivity therefore gives

~~~math
                h_j\le\lceil j/k\rceil(h_k+O(k^2/m)).
~~~

For sampling with replacement the same inequalities hold without the error, by independent addition.

Use (1) at mean digit $\lambda\sigma/2$. Conditional on the total digit count $K$, the reading has entropy $h_K$ for the relevant sampling convention. The count is binomial or Poisson with mean asymptotic to $k/2$. Its entropy is $O(\ln(k+1))$ by the geometric bound. Also $\mathbb E\lceil K/k\rceil\le1+o(1)$ by concentration and bounded second moments of $K/k$. Hence

~~~math
       (1-o(1))m\sigma\le \mathsf H(K)+\mathbb E h_K
                \le o(m\sigma)+(1+o(1))(h_k+O(k^2/m)).
~~~

Since $k^2/m=o(m\sigma)$ this proves (2). Revealing a uniform part of the sample costs at most the same disjointness error relative to the entropy of the remaining sample, by the first inequality of this section.

In particular if the binary log support on $I$ is $(1+o(1))m\sigma$, then the distinct-site sum in (2) has entropy $(1+o(1))m\sigma$ even after this revelation. Its mutual information with the revealed part is $o(m\sigma)$. The scale $\sigma$ can still tend to zero, so none of these statements alone gives uniform exponential growth.
