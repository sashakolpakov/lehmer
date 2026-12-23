# When the information variance per bit vanishes

## An exact alternative at every algebraic unit

Let $\alpha$ be a nontorsion algebraic unit. Let $`\epsilon_i`$ be independent fair bits, $`Y_n=\sum_{i=0}^{n-1}\epsilon_i\alpha^i`$ and $`\mu_n`$ its law. Use natural logarithms and put

~~~math
 H=\ln M(\alpha),\quad I_n=-\ln\mu_n(Y_n),\quad
 h=\lim_n \frac{\mathbb E I_n}{n},\quad
 v=\lim_n \frac{\mathrm{Var}(I_n)}n .
~~~

Equivalently $v$ measures the variance per bit of the log number of representations of the sampled sum. Both limits exist by the [native word limit theorem (8)](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word). We have $`0<h\le\min(H,\ln2)`$ by the entropy and embedding bounds there.

**Theorem.** With no restriction on the unit-circle conjugates or on drops of degree under powering,

~~~math
          \boxed{\qquad v=0\quad\Longleftrightarrow\quad
                          h=\min(H,\ln2).\qquad}                     \tag{1}
~~~

Thus for $`H<\ln2`$ there is a positive variance rate exactly when the entropy rate falls short of the log Mahler measure. The argument uses a translation of the whole sum by an arbitrary independent finite-valued variable. Under zero variance and at least one collision, the amount of information revealed about this variable is asymptotically zero in the middle of a long word. In fact every fixed translation is almost surely realizable by a finite change on the two-sided tape.

One direction follows quickly. If $h=\ln2$ there is no binary collision at any length by subadditivity, so the information is constant at each length. If $h=H$, the [embedding box count](exponential-precision-at-the-abel-maximum.md#the-rate-before-reduction) gives

~~~math
       \Pr(I_n>nH+u)\le(6n)^{\deg\alpha}e^{-u}.
~~~

Indeed sum the probabilities of the atoms smaller than $e^{-nH-u}$. Taking $u=\sqrt n$ and applying the centered limit theorem $`(I_n-nh)/\sqrt n\Rightarrow\mathcal N(0,v)`$ rules out $v>0$.

For the rest of the proof assume $v=0$ and $`h<\ln2`$. We will prove $h=H$.

## Attainable translations on the two-sided tape

Use independent fair bits indexed by all integers. For a finite interval $A$ write $`X_A=\sum_{i\in A}\epsilon_i\alpha^i`$, with law $`\nu_A`$ on $O=\mathbb Z[\alpha]$. This order contains all negative powers since $\alpha$ is a unit. Set $`A_n=[-n,n]\cap\mathbb Z`$, $`X=X_{A_n}`$ and $`\nu=\nu_{A_n}`$ when $n$ is understood. For $t\in O$ define

~~~math
    E_t=\{\text{a change of finitely many bits adds }t
                       \text{ to the sum}\},\qquad
    f_{n,t}=\sqrt{\nu(X+t)/\nu(X)} .
~~~

The event means that the finite polynomial of bit differences evaluates to $t$, with negative exponents allowed. We claim

~~~math
      f_{n,t}\longrightarrow\mathbf 1_{E_t}\quad\text{almost surely
        and in }L^1,\qquad R(t):=\Pr(E_t).                           \tag{2}
~~~

By the [zero-variance flip identity (4) and (5)](positive-information-variance-from-a-bilateral-character.md#a-flip-symmetry-forced-by-zero-variance), the realized probability ratio before and after flipping any one fixed bit tends to one. Almost sure convergence follows from reverse martingale convergence of both realized posteriors in (5), whose limits are positive almost surely. We work on a single conull set invariant under all finite flips, by intersecting its countably many images. Composing flips gives the conclusion for any finite replacement. On $`E_t`$ choose such a replacement. On its complement $\nu(X+t)=0$ for every $n$. Finally $`\mathbb E f_{n,t}^2\le1`$, so the convergence also holds in $L^1$.

The critical feature is that the probability of attaining $k\alpha^i$ has a positive lower bound **uniform in the integer $k$**. Write

~~~math
   \mathcal G=\bigcap_n\sigma(X_{A_n},\epsilon_j:j\notin A_n),\qquad
   m_i=\mathbb E(2\epsilon_i-1\mid\mathcal G),\qquad B_i=\{|m_i|<1\}.
~~~

Complete all fields by null sets. By the [posterior flip and entropy bounds (4), (7)](positive-information-variance-from-a-bilateral-character.md#an-obstruction-from-a-character),

~~~math
       \Pr(B_i)\ge1-h/\ln2>0,\qquad
       B_i\text{ is unchanged by flipping bit }i .
~~~

Every $\mathcal G$-event is unchanged almost surely by a finite pattern replacement that preserves the sum. In fact the observations in every sufficiently large window are identical before and after such a replacement, and each fixed flip map preserves tape measure. Apply this to the countably many events $`B_i`$ and intersect over them and all finite flips, also requiring posterior convergence at every site. This gives a common conull set closed under finite flips.

On $`B_i`$ we can realize either sign at $i$ by a finite change preserving the sum. To see this, the finite posterior probability of either sign converges almost surely to a positive value there. Hence at a sufficiently large finite window each sign occurs among the representations of the realized sum. Choose bit zero in this way, then flip it to one. The net change is $\alpha^i$ and the new tape still belongs to $`B_i`$. Iterating and using the reverse operation for negative integers proves

~~~math
                  R(k\alpha^i)\ge\Pr(B_i)\ge 1-h/\ln2
                     \qquad(k,i\in\mathbb Z).                         \tag{3}
~~~

## A measure on the torus of characters

Let $\widehat O$ be the compact torus of additive characters of $O$. There is a probability measure $\sigma$ on it with

~~~math
                    \int\chi(t)\,d\sigma(\chi)=R(t).
~~~

Indeed start with the probability densities $`|\sum_y\sqrt{\nu(y)}\chi(y)|^2`$ against normalized Haar measure. Their Fourier integrals at $t$ are $`\sum_y\sqrt{\nu(y)\nu(y+t)}=\mathbb E f_{n,t}`$. Take a weak subsequential limit and apply (2). The measure is invariant under $\chi(t)\mapsto\chi(\alpha t)$, by shifting the tape in the definition of $`E_t`$ and uniqueness of the Fourier coefficients.

## All finite translations are attainable

In fact $\sigma$ is the point mass at the trivial character. We use the ergodicity of all positive powers of the shift through the following contraction. For every finite family of complex numbers $`b_t`$,

~~~math
       \mathbb E\left|\sum_t b_t\mathbf 1_{E_t}\right|^2
          \le \int\left|\sum_t b_t\chi(t)\right|^2d\sigma(\chi).       \tag{4}
~~~

Indeed by (2) and Fatou the left side is at most the lower limit of the corresponding expressions with $`f_{n,t}`$. At each $n$,

~~~math
 \mathbb E\left|\sum_t b_t f_{n,t}\right|^2
    =\sum_{y:\nu(y)>0}\left|\sum_t b_t\sqrt{\nu(y+t)}\right|^2
    \le\sum_y\left|\sum_t b_t\sqrt{\nu(y+t)}\right|^2 .
~~~

Expand the last square. Its entries are the Fourier integrals above at the differences of indices, giving (4) in the limit.

Thus the rule $`W(\chi\mapsto\chi(t))=\mathbf 1_{E_t}`$ extends to a contraction from $L^2(\sigma)$ to $L^2$ of the tape by density of trigonometric polynomials. It preserves expectations. The rule also intertwines the action $\chi(t)\mapsto\chi(\alpha t)$ with the corresponding shift of the tape. Consequently it sends every function invariant under a positive power of this action to a constant. Indeed each nonzero power of the Bernoulli shift is ergodic, by independence on disjoint finite sets and approximation by cylinder functions.

Choose $q\ge1$ such that $\beta=\alpha^q$ has minimum degree among all positive powers. Then $\mathbb Q(\beta^j)=\mathbb Q(\beta)$ for every $j\ge1$. Write $\Lambda=\mathbb Z[\beta]$, and let $(S\chi)(t)=\chi(\beta t)$. Define the spectral sets

~~~math
   D=\{\chi:\chi(1)=1\},\qquad
   F_m=\{\chi:\chi(t)=1\text{ for every }t\in m\Lambda\}
                        \qquad(m\ge1).
~~~

We claim that $D$ is contained in $`\bigcup_{m\ge1} F_m`$ up to a $\sigma$-null set. Suppose the difference has positive measure. Start with this difference as the set $E$ and with the list consisting of the element $1\in\Lambda$. At each step we have a positive-measure set $E$ of characters killing a finite list with nonzero rational span $V$. Some $j\ge1$ has $\sigma(E\cap S^{-j}E)>0$, since disjoint translates would have infinite total measure. Replace $E$ by the intersection. Enlarge the list by the multiples of its elements by $\beta^j$. The new span is $V+\beta^j V$. If this equals $V$, the subspace is invariant under the entire field $\mathbb Q[\beta^j]=\mathbb Q(\beta)$, so it is the whole field. Otherwise the dimension has grown.

After finitely many steps the list generates a subgroup of finite index in $\Lambda$, containing some $m\Lambda$. This contradicts the initial exclusion of $`F_m`$ and proves the claim.

Multiplication by $\beta$ permutes the finite quotient $\Lambda/m\Lambda$, since $\beta$ is a unit in $\Lambda$. Thus $`D\cap F_m`$ is invariant under some positive power of $S$. Apply $W$ to its indicator, then take $m=l!$ and let $l\to\infty$. By the claim and $L^2$ continuity, $`W\mathbf 1_D`$ is constant. There is a second expression for the same image,

~~~math
       W\mathbf 1_D=\lim_{K\to\infty}\frac1K
                          \sum_{k=1}^K\mathbf 1_{E_k}
                                \qquad\text{in }L^2.                  \tag{5}
~~~

Indeed the averages of $\chi(k)$ converge boundedly to $`\mathbf 1_D`$. On $`B_0`$ every term on the right equals one by the construction in (3). Since $`\Pr(B_0)>0`$, the constant in (5) is one. Taking expectations gives $\sigma(D)=1$. Invariance under multiplication by $\alpha$ implies $\chi(\alpha^j)=1$ for every $j$ almost surely, proving the point mass assertion.

We have proved $R(t)=1$ for all $t\in O$. Therefore almost surely **every element of the order** is an attainable finite change. By (2),

~~~math
           \frac{\nu_{A_n}(X_{A_n}+t)}{\nu_{A_n}(X_{A_n})}
                        \longrightarrow 1
                 \qquad\text{almost surely and in }L^1 .             \tag{6}
~~~

For the $L^1$ assertion the ratios are nonnegative with means at most one and the limit has mean one. In particular the two laws before and after any fixed translation approach one another in total variation, using the overlap $`\mathbb E\min(1,f_{n,t}^2)`$.

## Adding arbitrary independent data costs vanishing information

Let $Z$ be independent with any fixed finite support in $O$, and write $\pi$ for its law. Then

~~~math
       \lim_{n\to\infty}\big(\mathrm H(X+Z)-\mathrm H(X)\big)=0,
                                \qquad X=X_{A_n}.                    \tag{7}
~~~

Indeed this difference is nonnegative and equals

~~~math
       \sum_z\pi(z)\,\mathbb E\left[
         -\ln\left(\sum_w\pi(w)\frac{\nu(X+z-w)}{\nu(X)}\right)
                                \right].
~~~

At each fixed $z$ of positive probability the integrand tends to zero by (6) and is bounded above by $-\ln\pi(z)$ from the term $w=z$. Apply the upper form of Fatou's lemma. The support and law of $Z$ are fixed before taking the limit.

## Putting the full expansion rate into independent blocks

Project the field into the product $V$ of its expanding real and complex embeddings, keeping one per complex pair. In real coordinates let $T$ act by multiplication by the corresponding conjugates, so $`|\det T|=e^H`$ and $`\|T^{-1}\|<1`$. Write $u$ for the projection of $1$. For $`r=\dim_\mathbb R V`$, the first $r$ vectors $u,Tu,\ldots,T^{r-1}u$ form a real basis by Vandermonde independence, and their integer span is a lattice $\Gamma$.

For a fixed large integer $l$, one can find a finite set $`D_l\subset O`$ with

~~~math
             \ln |D_l|\ge lH-O_\alpha(1)
~~~

such that $`\sum_{k=0}^{s-1}\alpha^{kl} z_k`$ is injective on $`D_l^s`$ for every $s$. Indeed choose those integer combinations of the first $r$ powers whose projections lie in $T^l B$, where $B$ is a centered ball of radius less than one eighth of the shortest nonzero lattice length. There are $`\gg_\alpha e^{lH}`$ such points. Translates of a bounded fundamental cell centered at these points cover $T^l(B/2)$ for all large $l$, since $`\|T^{-l}\|\to0`$. At the highest differing index, after scaling that term back to index zero, its norm is at least the shortest length. The sum of the earlier differences has norm at most $`2\,\mathrm{radius}(B)/(1-\|T^{-l}\|)`$, strictly smaller.

Now take $s$ independent uniform elements $`Z_k`$ of $`D_l`$ and add their sum with the indicated powers to a binary host of length $sl$. By independence and injectivity,

~~~math
 s\ln|D_l|\le
     \mathrm H\left(Y_{sl}+\sum_{k=0}^{s-1}\alpha^{kl}Z_k\right)
     \le\mathrm H(Y_{sl})+
        \sum_{k=0}^{s-1} I(Z_k;Y_{sl}+\alpha^{kl} Z_k).
~~~

For the last inequality add the blocks in order. Previously added independent noise only decreases the next information cost. Scale each term by $\alpha^{-kl}$ and apply (7). At fixed $l$ and $\delta>0$ all but a bounded number of boundary terms cost at most $\delta$ as $s\to\infty$, by restricting the scaled host to a sufficiently large centered interval. The others cost at most $`\ln|D_l|`$. Divide by $s$ and let $s\to\infty$ to obtain

~~~math
                     lH-O_\alpha(1)\le\ln|D_l|\le lh+\delta .
~~~

Letting $l$ grow gives $H\le h$, completing (1).

## Consequence for the multiplicity question

For a fixed unit with $`0<H<\ln2`$, (1) separates two possibilities at the [integer comparison of multiplicities](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime). If $`h<H`$, the limiting Gaussian tail for **every** fixed positive multiple of $\sqrt N$ in the log ratio is positive. If $h=H$, all those limits vanish. The [bilateral character obstruction](positive-information-variance-from-a-bilateral-character.md#constructing-the-character-for-a-hyperbolic-unit) rules out the second case at hyperbolic units. At units with conjugates on the circle the theorem makes no claim of strict entropy loss. Even in the first case it gives no bound on the tail uniform in the unit. These are limitations for the proposed uniform counting inequality.
