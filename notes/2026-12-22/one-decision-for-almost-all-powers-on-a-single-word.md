# One decision for almost all powers on a single word

Consider the first $n$ powers of a multiplier of order at least $n$ at an $n$-bit prime. Let $S$ be the natural log of the number of distinct binary subset sums. We give a finite inequality and an equivalent target for $S\gg n$. The test uses only random triangles with vertices $0,\pm x^i,\pm x^j$ and their edges.

If uniform exponential growth fails, then on certain inputs and at the rate giving half overlap, the following must happen. Draw **one** random list and **one** word on it. With probability tending to one half, almost every power translates the observed sum to a sum with nearly the same number of representations. With probability tending to one half, almost every power translates it to one with a negligible relative count. The decision is shared across the full interval of powers, including sites far apart.

## A finite test

Let $b=\ln 2/\ln 3$. There are $n$ slots. For a retained slot draw two independent uniform indices $i,j$ in $[0,n)$ and two independent fair signs $\sigma,\tau$. Use the three labeled vertices

~~~math
                         0,\quad \sigma x^i,\quad \tau x^j
~~~

in the additive group modulo $p$. Even coincident vertices have distinct labels. Slots are independent.

* An edge slot is retained with probability $q$. Reveal one uniformly random edge, then choose a uniform endpoint.
* A triangle slot is retained with probability $bq$. Choose a uniform vertex.

Reveal all retentions, indices, signs and edges. Only the endpoint or vertex choices are hidden. Unretained slots contribute zero. Let $`G_e(q),G_t(q)`$ be the mean entropy in nats of the sum given this information when all $n$ slots use respectively the edge or the triangle rule. Both experiments supply $nq\ln2$ nats of input entropy in expectation.

For the **mixed list**, draw $K$ uniformly from $0,\ldots,n-1$. Use $K$ edge slots and $n-1-K$ triangle slots. Given this list let $r(z)$ count words of sum $z$. Sample a uniform word and call its sum $Z$. Define

~~~math
 \begin{aligned}
     R_i&=\frac{r(Z+x^i)}{r(Z)},\qquad
     L_i=\min(1,R_i),\qquad A=\frac1n\sum_{i=0}^{n-1}L_i,
     \\ F(q)&=\mathbb E A .
 \end{aligned}
~~~

Thus $A$ depends on a single list and word. Given the list, the mean of $`L_i`$ is the overlap of the sum law with its translate, the sum of the smaller of their masses at every point. It is nondecreasing on adding independent slots by contraction of total variation. Hence $F$ is nondecreasing, is continuous by finite sampling and has $F(0)=0$. Write $`q_\lambda`$ for its first crossing of $`0<\lambda<1`$ when it exists.

**Finite inequality.** For $`0<q\le1`$, with an absolute implied constant,

~~~math
 \boxed{\displaystyle
  \mathbb E\min_{e\in\{0,1\}}\frac1n\sum_{i=0}^{n-1}
                \min(1,|R_i-e|)^2
      \ \ll\ \frac{G_e(q)-G_t(q)}{nq\ln2}.}                          \tag{1}
~~~

In particular $\mathbb E[A(1-A)]$ is at most a constant times the square root of the right side, by Cauchy–Schwarz. The inequality applies with any list of group elements in a finite abelian group in place of the powers.

**Consequence under failure.** If $S\gg n$ fails, there is a sequence of prime inputs with order greater than $p^{1/3}$, $S/n\to0$ and $S\to\infty$ on which for every fixed $`0<\lambda<1`$ the crossing exists eventually and

~~~math
 \boxed{\displaystyle
      q_\lambda\sim\frac{S}{n\ln2},\qquad
      A\ \Longrightarrow\ {\rm Bernoulli}(\lambda)
                          \quad\text{at }q_\lambda .}                \tag{2}
~~~

Moreover, setting $`E=1_{\{A>1/2\}}`$, for every fixed $\epsilon>0$ we have

~~~math
         \mathbb E\frac1n\#\{i:|R_i-E|>\epsilon\}\longrightarrow0.   \tag{3}
~~~

The conclusion about $A$ is stronger than a binary limit at a single random site. For instance at half overlap it gives $`\mathop{\mathrm{Var}}(A)\to1/4`$, the largest possible variance.

## The entropy of a triangle

For a probability triple $`v=(v_0,v_1,v_2)`$ write $h$ for binary entropy in nats and put

~~~math
     g(v)=\frac{\mathsf H(v)}{\ln3}
        -\frac1{2\ln2}\sum_{a\lt c}(v_a+v_c)
                                    h\left(\frac{v_a}{v_a+v_c}\right),
~~~

taking mass-zero terms as zero. Then

~~~math
        g(v)\gg\min\{\mathsf H(v),\ln3-\mathsf H(v)\}.               \tag{4}
~~~

In particular the only zeros are the three point masses and the uniform law. To prove it, write $c=2(1-\ln2/\ln3)$, so $`1/2<c<1`$. On expanding,

~~~math
     2\ln2\,g(v)=\sum_a f(v_a),\qquad
       f(t)=-(1-t)\ln(1-t)+ct\ln t.
~~~

On a boundary edge this sum is $(1-c)h(t)$. At an interior minimum all three derivatives agree. Since $f''(t)=c/t-1/(1-t)$ changes sign once from positive to negative, there are at most two distinct coordinates. A strictly concave coordinate value cannot occur twice at a minimum, by varying those two coordinates oppositely. Thus it suffices to check $B(s)=2f(s)+f(1-2s)$ for $`0<s\le1/3`$. We have

~~~math
   B(0)=B(1/3)=B'(1/3)=0,\qquad
   \tfrac12 B''(s)=-\frac1{s(1-s)}+\frac c{s(1-2s)} .
~~~

This derivative changes sign once from negative to positive in the interval. Strict convexity up to the right endpoint gives strict positivity after the inflection point and there. Concavity on the remaining interval gives strict positivity all the way back to zero, excluding the endpoint.

Near a point mass with remaining mass $t$, the sum of the three $f$ terms is $(1-c)t\ln(1/t)+O(t)$ uniformly over the split of $t$. Near uniformity $f''(1/3)>0$ gives a positive quadratic lower bound, and the entropy deficit is quadratic. Compactness proves (4).

## Comparing one slot at a time

Allow the mixed list to use rates $u,w$ for its edge and triangle rules, retaining triangle slots at $bw$. Against this noise test a fresh independent triangle.

Let $U(u,w)$ be the mean information in the observation about an endpoint given a known uniform edge, divided by $\ln2$. Let $V(u,w)$ be the mean information about a uniform vertex divided by $\ln3$. In both cases we condition on the mixed list and on the test indices and signs. The observation is the sum after addition of the test label's value. Given the output and the indices let $v$ be the posterior of the three labels for the vertex experiment. We can sample the edge experiment by taking this same uniform vertex and revealing one of its two incident edges uniformly. Hence

~~~math
        U-V=\mathbb E g(v)\ge0,\qquad 0\le V\le U\le1 .             \tag{5}
~~~

Both informations are nonincreasing in either rate by adding independent noise. Replace the slots from one end of the list, changing the triangle rule to the edge rule. The information about a new label equals the increase in entropy of the sum on adding it. Averaging the $n$ increments gives

~~~math
         \frac{G_e(u)-G_t(w)}{n\ln2}=uU(u,w)-wV(u,w).               \tag{6}
~~~

Write $`D_e(a)=\min(1,|a-e|)^2`$ and restrict the test to $\sigma=\tau=-1$, an event of probability $1/4$. On the further event that the chosen label is zero, the output is $Z$ and the posterior is proportional to $`(1,R_i,R_j)`$. Pointwise,

~~~math
      v_0\min_{e\in\{0,1\}}
               \left[D_e(v_1/v_0)+D_e(v_2/v_0)\right]\ll g(v).       \tag{7}
~~~

Use zero for the left side at $`v_0=0`$. Near uniformity choose $e=1$, near the first point mass choose $e=0$, and near either other point mass use the bound $`2v_0`$. These bounds follow from (4) and away from these neighborhoods compactness suffices. Conditioning on the chosen label zero weights the posterior law by $`3v_0`$ at these fixed signs. The sign restriction costs a factor of at most four since $g\ge0$. Thus (7) bounds the expected two-site minimum by $O(U-V)$.

For numbers $a\ge0$ write $`e(a)=1_{\{a>1/2\}}`$. If two choices $e(a),e(a')$ differ, the two-site minimum is at least $1/4$. Conditional on the list and word, the sites are independent uniform. The fraction whose choices differ from the majority is at most the probability that the two choices differ. The cost of the majority choice is at most the mean individual minimum plus that fraction. This proves (1) by (5)–(6).

## The transition

Under failure choose the [units and prime reductions](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start) of degree $d$, log Mahler measure $H\to0$, $d\ln(6n)=o(nH)$ and order greater than $p^{1/3}$. Write $\rho=H/\ln2$. As in [the homogeneous entropy estimate (5)](a-common-erasure-experiment-at-the-critical-sample-size.md#two-homogeneous-entropies), $S\sim nH$. For fixed $z>0$ we have

~~~math
        \frac{G_e(z\rho)}{nH},\quad\frac{G_t(z\rho)}{nH}
                            \longrightarrow\min(z,1).               \tag{8}
~~~

Indeed apply the [entropy theorem for several independent positions](the-entropy-of-samples-with-several-independent-positions.md) in dimension two. The known colors specify the signs and, for the edge experiment, the edge. The vector alphabets are the three vertices $`0,\sigma e_1,\tau e_2`$ in the standard basis, or two of them, with the uniform law. The number of retained slots divided by $nH$ tends in probability to $z/\ln2$ or $z/\ln3$ respectively, with bounded second moments. Conditioning on this number proves (8). Monotonicity gives the same conclusion when $z$ tends to a positive constant.

Put $u=\alpha\rho,w=\gamma\rho$ in (6). For $`0<\alpha<\gamma<1`$ we get

~~~math
           (\gamma-\alpha)(1-V)+\alpha(U-V)\longrightarrow0 .
~~~

Thus $U,V\to1$, including at the smaller common rate $\alpha\rho$. For $\alpha>\gamma>1$ we get

~~~math
                (\alpha-\gamma)U+\gamma(U-V)\longrightarrow0 ,
~~~

so $U,V\to0$, including at the larger common rate $\alpha\rho$. Since a positive proportion of edges test a single power against zero, its mean normalized bit information tends respectively to one and zero. If $v$ is the binary posterior probability, its normalized entropy $h(v)/\ln2$ and $2\min(v,1-v)$ have the same extrema at the same points. The mean of the second is exactly the overlap. It follows that $F(\alpha\rho)$ tends to zero below one and to one above one. This gives the crossing and its location in (2).

At this crossing (8) makes the right side of (1) tend to zero. For each list and word let $e$ attain its minimum. Then $`|A-e|`$ is at most the square root of the minimum. Thus $e$ and $E$ disagree with vanishing probability. Since $\mathbb E A=\lambda$, (2) and (3) follow. The same proof using both signs in the two-site average gives (3) simultaneously for the positive and negative translates with the same $E$.

## The remaining finite inequality

For every input write $m$ for the maximum size of a sublist of the powers with distinct subset sums. We have

~~~math
                      F(q)\le \frac{2(n-1)q}{m}.                    \tag{9}
~~~

Indeed at a fixed mixed list, for any such sublist the sum of overlaps on it is at most $\mathsf H(Z)/\ln 2$ by the [independent bit argument for (4)](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation). To see this directly, add a fair bit at each sublist site. The conditional entropy of the bits given the noisy reading is at most the noise entropy by injectivity. By the chain rule it is at least the sum of the entropies for each bit given the noisy reading and **all** the other bits. Each such entropy is at least $\ln2$ times the overlap, since $h(v)\ge 2\ln2\min(v,1-v)$.

Translate an $m$-set of indices by each of the $n$ cyclic rotations modulo $n$. Split the rotated set at the wrap. Each part still has distinct binary sums since its powers are multiplied by a common scalar. Summing the two bounds over rotations counts each site $m$ times. Take expectations and use the input entropy bound $(n-1)q\ln2$ to obtain (9).

Consequently uniform exponential growth is equivalent to the following estimate with one absolute constant $\delta>0$. At every sufficiently large $n$-bit prime and multiplier of order above $p^{1/3}$ for which the half crossing exists,

~~~math
       \boxed{\displaystyle
          q_{1/2}+\mathbb E[A(1-A)]\ \ge\ \delta
                           \qquad\text{at }q=q_{1/2}.}               \tag{10}
~~~

Indeed uniform growth implies $m\gg n$ by the [shattering estimate](a-common-erasure-experiment-at-the-critical-sample-size.md#what-uniform-exponential-growth-would-imply), so (9) suffices. Conversely failure forces both terms to vanish by (2). Since $\mathbb E A=1/2$, the second term is exactly $`1/4-\mathop{\mathrm{Var}}(A)`$. Thus the missing bound asks for a fixed loss from the maximum possible variance if the crossing rate is small. The variance includes randomness of the list as well as of the word. The bound (10) remains open.
