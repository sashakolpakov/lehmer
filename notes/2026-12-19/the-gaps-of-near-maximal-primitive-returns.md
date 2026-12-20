# The gaps of near-maximal primitive returns

Consider an algebraic unit with a positive real conjugate $e^g>1$. A primitive return is a signed sum of distinct integer powers equal to zero with no nonempty proper zero subsum. Identify translations of the exponents and simultaneous reversals of all signs. Order the powers by **decreasing** exponent and choose the first sign positive. Write the exponents as $e_1>\cdots>e_k=0$ and the signs as $\sigma_i$. Record the list of pairs

~~~math
              y_i=(e_{i-1}-e_i,\sigma_i),\qquad 2\le i\le k.
~~~

There is no span restriction. The [unrestricted count](primitive-returns-counted-at-one-expanding-conjugate.md) has upper exponential base $(2+o(1))/g$ as $g\to0$. Here we study **which lists** can carry that rate. Earlier [sign run and gap bounds](../2026-12-11/how-sign-runs-and-exponent-gaps-bound-primitive-partitions-at-a-salem-number.md) concern the number of partitions of a fixed word. We allow an arbitrary family of distinct primitive returns.

Let $g\to0$, $k\to\infty$, and let $\mathcal F$ be any family at weight $k$ satisfying

~~~math
             \ln|\mathcal F|\ge(k-1)\ln(2/g)-o(k).                    \tag{1}
~~~

Choose one member uniformly. Let $\widehat\mu_l$ be the empirical probability distribution of all $k-l$ consecutive blocks of length $l$ in its list, with $l\ge1$ fixed. Define $\pi_g$ by

~~~math
                 \pi_g(d,\sigma)=\tfrac12(1-e^{-g})e^{-g(d-1)}
                 \qquad(d=1,2,\ldots,\quad \sigma=\pm1).
~~~

**Theorem.** For any sequence of events $E$ on blocks of length $l$ and any fixed $\epsilon>0$,

~~~math
           \Pr\left(\left|\widehat\mu_l(E)-\pi_g^{\otimes l}(E)\right|
                    >\epsilon\right)\le \exp(-c_{\epsilon,l} k)         \tag{2}
~~~

eventually, uniformly in $E$. The events can see the exact integer gaps. If $kg^l\to\infty$ the same bound holds for the **total variation distance** between the two distributions.

Thus after multiplication by $g$ the gaps have the limiting local law of independent exponential variables of mean one, together with independent fair signs. For example, the proportion of sign changes tends to $1/2$. We will also obtain uniform local distributions for the occupied exponents modulo every fixed integer. In a hypothetical sequence of Salem numbers tending to one, families meeting (1) can be chosen with $kg^l\to\infty$ for every fixed $l$.

## A weighted count for prescribed blocks

Set $m=k-1$. Choose one of the $l$ offsets for grouping the list into consecutive disjoint blocks of length $l$, ignoring incomplete ends. Let $W$ be the product over these blocks of an arbitrary weight $w$ on integer gap and sign lists of length $l$, where $0<c\le w\le C<\infty$. We claim, uniformly in the weight subject to these bounds,

~~~math
   \frac1m\ln\left((g/2)^m\sum_{\text{primitive shapes}} W\right)
       \le \frac1l\ln\mathbb E_{\pi_g^{\otimes l}} w+o(1) .            \tag{3}
~~~

The error tends to zero as $g\to0$ and $k\to\infty$. An empty sum has log equal to $-\infty$.

### An integral identity with arbitrary weights

Use the signed residual $x$, the partial sum divided by the magnitude of the last term read. One step with log gap $s$ and next sign $\sigma$ sends $x$ to $e^s x+\sigma$. Let $T_z$ be the composition of $l$ such steps, in order, for $`z=((s_i,\sigma_i))_{i=1}^l`$. Write $S=\sum_i s_i$. Give each gap cell $((d-1)g,dg]$ the integer label $d$ and extend $w$ to $z$ by these labels and the signs. Use Lebesgue measure on the positive gaps and counting measure on signs, with product denoted by $dz$.

Fix $0<\gamma<1$. Put

~~~math
      Z=\int w(z)e^{-\gamma S}\,dz
       =(2/\gamma)^l\,\mathbb E_{\pi_{\gamma g}^{\otimes l}}w .
~~~

Take $z$ with probability density $w(z)e^{-\gamma S}/Z$. There is a real random variable $X$ with

~~~math
                   X\ \stackrel{\rm law}=\ T_z^{-1}(X'),
~~~

where $X'$ is an independent copy independent of $z$. Indeed the inverse has linear coefficient $e^{-S}$ and translation of magnitude at most $l$. Its mean linear coefficient is bounded away from one uniformly in $w,g$, since the sampling density is bounded below by a constant times that for independent rate-$`\gamma`$ exponential gaps and fair signs. Composing independent inverse maps, adding each new map on the inside and starting at zero, therefore gives an absolutely convergent series with uniformly bounded first moment.

For $f(x)=\mathbb E|x-X|^{-\gamma}$ the scaling of the kernel cancels the exponential in the density, giving

~~~math
                  \int w(z) f(T_z(x))\,dz=Z f(x).                     \tag{4}
~~~

All constants until the end of the proof of (3) may depend on $\gamma,l,c,C$.

### Comparing a discrete path with its whole cell

The density of $X$ away from zero is bounded by $C_1/|x|$. Indeed condition in the inverse recursion on everything except the first gap. The result is $e^{-s_1}V$ for a fixed real $V$, and the conditional density of $s_1$ is bounded by $(C/c)\gamma e^{-\gamma s_1}$. The claim follows by changing variables, allowing a possible atom at zero. In particular for $x\ne0$,

~~~math
      c_1(1+|x|)^{-\gamma}\le f(x)\le C_2|x|^{-\gamma}.               \tag{5}
~~~

The lower bound uses the first moment. For the upper bound integrate over $|X-x|\le |x|/2$ using the density estimate, and bound the kernel directly elsewhere.

If $|y-x|\le h|x|$ with $0<h\le1/8$, we also have

~~~math
          |f(y)-f(x)|\le C_3 |x|^{-\gamma} h^{1-\gamma}.               \tag{6}
~~~

On $|X-x|\le 2h|x|$ integrate both kernels against the density bound. From $2h|x|$ to $|x|/2$ bound the difference of the kernels by $C_4h|x||X-x|^{-1-\gamma}$ and integrate. Outside this range the bound $C_4h|x|^{-\gamma}$ suffices.

Fix $0<\eta<1/2$. In a discrete path with initial and all successive residuals of modulus bigger than $\eta$, perturb each log gap by at most $g$. Over at most $l$ steps each relative change of residual is $O_{\eta,l}(g)$, since at a step $x'=e^s x+\sigma$ the ratio $e^s|x|/|x'|$ is at most $1+1/\eta$. By (5)–(6), $f$ at the terminal point changes by a relative $o_\eta(1)$ uniformly. Here and below $o_\eta(1)$ tends to zero with $g$ at fixed $\eta$ and the other fixed parameters.

Use this on each path with discrete gaps $g d_i$, $d_i$ positive integers, and the cell $((d_i-1)g,d_i g]$ in each variable. The cells have disjoint interiors and $w$ is constant on each for the given signs. Hence the sum of $w f$ at the ends of the permitted paths, multiplied by $g^l$, is at most

~~~math
                      (1+o_\eta(1)) Z f(x)                             \tag{7}
~~~

by (4). This direct comparison allows a weight changing at every integer gap.

For a step without a block weight we also need an absolute factor, uniform as $\eta$ decreases. Put

~~~math
                 T h(x)=\sum_{\sigma=\pm1}
                      \int_0^\infty h(e^s x+\sigma)\,ds .
~~~

We claim $Tf(x)\ll f(x)$ when $x\ne0$. For $p(x)=|x|^{-\gamma}$, substitution $t=e^s|x|$ gives $Tp(x)\ll p(x)$ everywhere off zero and $Tp(x)\ll\ln(2/|x|)$ on $0<|x|<1/2$. Indeed the singularity at $t=1$ is integrable and for $t>2$ the integrand against $dt/t$ is $O(t^{-\gamma})$. This and (5) suffice for $|x|\ge1/2$. Near zero, (4) gives $f(x)\gg T^l f(x)\gg\ln(2/|x|)$, since $T^{l-1}f$ is bounded below by a positive constant on $[-2,2]$ by (5) and restriction of gaps to $[0,1]$. In the first step one can integrate up to $s=\ln(1/|x|)$. This proves the claim. Thus the one-step sum of $f$ at permitted successors, multiplied by $g$, is at most $C_5 f(x)$ for sufficiently small $g$ depending on $\eta$. This applies on any translate of $g\mathbb Z$ restricted to nonnegative log gaps, by using the interval $[s,s+g)$ at every grid point and (6).

### Counting the replacements

Use the [small partial sum procedure](primitive-returns-counted-at-one-expanding-conjugate.md#replacing-small-partial-sums). Starting with the powers as singleton blocks, sort by nonincreasing magnitude of block sums and replace the shortest prefix with absolute residual at most $\eta$ by its sum. Repeat until the total is zero. Primitivity prevents earlier zeros. This gives a plane tree with $k$ leaves and $b$ internal vertices. At each vertex, its ordered children have relative magnitudes determined up to individual integer powers of $e^g$. The relative shifts and signs determine the parent shape.

Each vertex has one last step. From a residual $x$ this step is possible only for $|x|\le 1+\eta$, where $f(x)$ is bounded below. At the root the sign and shift for reaching zero are unique if possible. At any other vertex there are at most $1+3\eta/g$ choices since the log gap lies in an interval of length at most $\ln((1+\eta)/(1-\eta))$. Thus in counts with a factor $g$ per step, the last step costs at most $C_6g f(x)$ at the root and $C_6(g+\eta) f(x)$ elsewhere.

At a vertex use the actual signs of its children. Allow both signs at the first child, starting the residual at $1$ or $-1$, and count both sign choices thereafter. We may record the actual orientation of every subtree and ignore inconsistent choices between a child's recorded orientation and its sign at the parent. This can only increase the bound.

There are $m$ adjacent child pairs summed over the vertices. All but at most $2(b-1)$ are pairs of leaves, since each nonroot internal vertex touches at most two pairs in its parent. Adjacent sibling leaves are consecutive original terms. Indeed at every replacement the still unmerged leaves are a suffix of the original list, and the leaves taken in that replacement come from the start of this suffix. Their order is preserved since distinct powers have distinct magnitudes. Thus a run of consecutive leaf children gives consecutive original gaps with their actual signs. Its gaps are positive integer multiples of $g$ in log magnitude.

Apply (7) on each prescribed group of $l$ such steps lying inside a single run and avoiding its vertex's last step. There are at most $2b$ runs. Guessing the initial alignment modulo $l$ at each run costs at most $l^{2b}$. All but $O_l(b)$ of the original groups are used, since the missing adjacencies, the last steps and the run boundaries can interrupt only that many. Bound the missing weights by $\max(1,C)$ each, and count the remaining $O_l(b)$ nonterminal steps by the unweighted one-step estimate. In summing the successive choices backwards at a vertex, every estimate replaces the final potential by a multiple of the preceding one. Initially $f(\pm1)$ is bounded. All estimates are uniform over the fixed normalized child shapes. Consequently for a fixed tree,

~~~math
       g^m\sum W
         \le C_7^b g(g+\eta)^{b-1}
                    \big((1+o_\eta(1))Z\big)^{m/l}.
~~~

In replacing the actual number of groups by $m/l$ we used that $Z$ is bounded above and below. The constants $C_i$ here are independent of $\eta$.

As in the replacement count, the number of plane trees is at most $\binom{2k}{b-1}\binom{k}{b-1}$. Summing adds at most a factor $(1+\sqrt{C_7(g+\eta)})^{3k}$ after extracting $C_7 g$. First let $g\to0$, $k\to\infty$, then $\eta\to0$ at fixed $\gamma$. The right side of (3) is obtained by finally sending $\gamma$ up to one. Indeed $\pi_{\gamma g}$ and $\pi_g$ differ in total variation by at most the distance between exponential laws of rates $\gamma$ and one, by coarsening into the same gap cells. This tends to zero uniformly in $g$. The boundedness assumptions on $w$ make the comparison of log expectations uniform too. This proves (3).

## From counts to empirical distributions

Take $w=\exp(t\mathbf1_E)$ for a fixed real $t$ and write $p=\pi_g^{\otimes l}(E)$. Under uniform sampling from $\mathcal F$, (1) and (3) bound the log moment generating function for the number of hits in any disjoint grouping by

~~~math
              (m/l)\ln(1-p+p e^t)+o(k).
~~~

The second derivative of the logarithm in $t$ is at most $1/4$. Applying the exponential Markov inequality for small fixed positive and negative $t$ bounds deviations of any fixed size in the fraction of hits by $\exp(-c_{\epsilon,l} k)$. The empirical frequency of overlapping blocks is a weighted average over the $l$ offsets. This proves (2).

For total variation choose $D=\lceil C_\epsilon/g\rceil$ so the product law has probability below $\epsilon/4$ of any gap exceeding $D$. On the remaining finite list of $(2D)^l$ possible blocks, apply (2) to every subset. There are $\exp(o(k))$ subsets if $kg^l\to\infty$. The event that a gap exceeds $D$ is another test in (2). Taking the deviation tolerances there sufficiently small gives the asserted bound.

### The residues of the actual occupied sites

Fix a modulus $q$ and a finite partition of the positive half-line into intervals. For site $i\ge2$ record the interval $J_i$ containing $g(e_{i-1}-e_i)$, the sign $\sigma_i$ and $e_i\bmod q$. For every fixed length, the empirical law of consecutive records converges in probability to independent draws of

* the interval of a mean-one exponential variable,
* a fair sign,
* a uniform residue modulo $q$,

with independence also within each record. The conclusion allows any fixed choice of conventions on interval endpoints.

First replace $e_i$ by $e_{i-1}-e_i$ in the residue entry. This assertion follows from (2), since summing the geometric probabilities on any one residue in an interval gives in the limit $1/q$ times its exponential mass, by Riemann sums. To recover actual positions, consider any deterministic sequence on which all these finite block laws for differences converge. Let $h$ be the entropy of a single limiting record in nats. For any $a\ge2$ the empirical entropy of $a$ consecutive site records has lower limit at least $(a-1)h$. Indeed they determine the $a-1$ difference records after the first one, up to a negligible change of endpoints in the empirical sample. For $a$ a multiple of $b$, split the $a$ records into groups of $b$. Subadditivity bounds their entropy above by $a/b$ times the empirical entropy of a $b$-block, up to $o(1)$ for fixed $a,b$ since shifting the averaging interval changes only a bounded number of samples. Letting $a$ grow proves that every subsequential limit of the $b$-block site law has entropy at least $bh$. The interval and sign marginals and the upper bound $\ln q$ for a residue force equality, with the claimed independence. This deterministic implication gives convergence in probability by subsequence extraction, or by choosing a sequence violating the conclusion while meeting increasingly many of the difference tests.

## Application to Salem inputs

Along any hypothetical sequence of Salem numbers tending to one, put $g=\ln M(\beta)$. The [large-weight primitive count, (2) and its fixed-unit application](../2026-12-18/primitive-returns-beyond-an-exponential-weight-cutoff.md#one-coefficient-on-an-arbitrarily-slowly-growing-interval) gives, for each fixed $0<\epsilon<1/10$ and all sufficiently small $g$ on the sequence, a weight $k$ with

~~~math
          k>\exp((a\ln(1/a))^{-1/4}),\qquad
          A_k\ge ((2-\epsilon)/a)^{k-1},\qquad a/g\to1 .
~~~

Indeed take the reducing primes there sufficiently large for each fixed unit so the partitions lift. Distinct conjugates of a Salem number have nontorsion quotient, since sending one to the unique expanding root makes the other smaller in modulus. Normalizing at either extreme term counts each shape once. Let $\epsilon$ decrease sufficiently slowly. These families meet (1) and $kg^l\to\infty$ for every fixed $l$. Hence the total variation conclusion applies to the unscaled integer gaps and signs at every fixed block length.

This controls the frequency of each local configuration. It gives no bound on the size of a single exceptional gap or on the dependence between sites far apart, and leaves the Salem gap open.
