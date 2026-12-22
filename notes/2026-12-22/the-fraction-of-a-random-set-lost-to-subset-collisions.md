# The fraction of a random set lost to subset collisions

Use the first $n$ powers starting at one. For a set $I$ of positions let $\Sigma(I)$ be its ordinary binary subset sums. Write

~~~math
      D(I)=|I|-\log_2|\Sigma(I)|,\qquad
      L(I)=\min_{S\subseteq I}
             \big\{|I\setminus S|:|\Sigma(S)|=2^{|S|}\big\}.
~~~

Thus $0\le D(I)\le L(I)$. The second number counts the fewest deletions needed to make all subset sums distinct. We use a uniform set of $b$ positions, $q=b/n$, or independent retention with probability $q$.

## A finite test with ordinary subset sums

Take an $n$-bit prime $p$ and $x$ of order above $p^{1/3}$. Set

~~~math
 s=\frac{\log_2|\Sigma([0,n))|}{n},\qquad
 m=\lfloor\ln(1/s)\rfloor,\qquad
 b=\lfloor n e^{-m}/m^6\rfloor .
~~~

**Open sufficient inequality.** For arbitrarily large integer bands $m$, at all sufficiently large widths depending on the band and every such multiplier in the band, show that a uniform $b$-set satisfies

~~~math
             \boxed{\displaystyle
                        \mathbb E L(I)\ge b e^{-m^2}.}                \tag{1}
~~~

A lower bound with $D$ in place of $L$ also works. These use only ordinary subsets, with no repetitions or requirement on disjointness between two words. A positive answer would prove uniform exponential growth.

We prove that if growth fails, for every sufficiently large fixed $m$ there are arbitrarily large inputs of that band with

~~~math
      \mathbb E L(I)\le C b e^{-c m^3},\qquad
      \Pr\{L(I)>C b e^{-c m^3}+v\}\le e^{-v}\quad(v>0),              \tag{2}
~~~

for absolute positive constants $C,c$. This is a bound at a **linear** sample size. The same conclusion holds for independent retention at $q=b/n$.

## An exponential moment by packing relations

Work first on $n$ distinct integer powers of an algebraic unit $\beta$ with $`0<H=\ln M(\beta)\le1/10`$. The exponents need not be consecutive. A signed binary relation is a nonzero returning vector with entries $0,1,-1$. Suppose there is no such relation of size below $K\ge2$. This condition only concerns signed binary relations. Any subrelation of such a vector also has coefficients $0,1,-1$.

In each sampled $I$ take a maximal family of disjoint supports of signed binary relations. The union meets every relation on $I$, so it has size at least $L(I)$. Choose a sign pattern for each and sum them. The result is **one** signed binary return with cost equal to that union size. Use the zero vector for the empty family. No count of the possible decompositions is necessary.

A prescribed set of size $l$ is present with probability at most $q^l$ under either sampling law. Therefore for $a>0$ the [two-sided contour bound (1)](a-two-sided-contour-bound-for-integer-relations.md) gives

~~~math
    \boxed{\displaystyle
        a\mathbb E L(I)\le\ln\mathbb E e^{aL(I)}
          \le \ln W_K(q e^a)
          \le C_1 n q e^a (C K^2 q e^a/H)^{K-1}}                    \tag{3}
~~~

whenever $`CK^2 q e^a/H\le c_0`$. The middle inequality sums over all possible output vectors of the packing. This bound holds also on prime reductions preserving the signed binary relations of the list.

More generally fix a set of deletions of minimum size $`L_{<K}(I)`$ meeting all relations of size below $K$. Choose one such set deterministically given $I$. On the residue the same packing has no nonempty subrelation of size below $K$. Its output is still supported on the original random sample. Hence **without any exclusion assumption**, (3) holds with $`L(I)-L_{<K}(I)`$ on the left and inside the exponential. This bounds what can be gained by knowing all longer relations after the short ones have been covered.

For (2) put $h=e^{-m}$. Use the [choice of powers and prime reductions in a fixed band](a-fixed-band-test-at-linear-word-lengths.md#simultaneous-estimates-under-failure) with $h/4\le H\le h$ and all relations of cost below $`K=\lfloor c_2 m^3\rfloor`$ excluded. The constant $`c_2>0`$ is absolute and sufficiently small. Now $q\le h/m^6$, so at $a=1$ the base in (3) is at most $`\min(c_0,1/2)`$. This gives (2) by Markov's inequality.

The same proof works at $q\le h/f(m)$ with any prescribed $f(m)\to\infty$ by choosing $`K=\lfloor c_2\sqrt{f(m)}\rfloor`$. It gives an upper bound $C\exp(-c\sqrt{f(m)})$ on the expected fraction lost. For instance, for any fixed $\delta>0$, one may take $f(m)=m^{2+\delta}$ and replace the target fraction in (1) by $e^{-m}$.

## Leading term at a fixed unit

Let $r$ be the minimum size of a signed binary relation on the full list. Assume this minimum exists. Write $`A_r`$ for the number of distinct supports of size $r$ carrying such a relation. A support of minimum size has just one sign pattern up to global sign, since two inequivalent patterns would give a shorter relation by taking half their sum or difference.

For either sampling law let $`\pi_r`$ be the inclusion probability of a fixed $r$-set, equal to $q^r$ for independent retention and $\binom br/\binom nr$ at fixed size. Then, uniformly in the width and the degree for fixed $H,r$ as $q\downarrow0$,

~~~math
 \boxed{\begin{aligned}
       \mathbb E L(I)&=A_r\pi_r+O_{H,r}(n q^{r+1}),
       \\ \mathbb E D(I)&=
             \log_2\left(\frac{2^r}{2^r-1}\right) A_r\pi_r
                                  +O_{H,r}(n q^{r+1}).
 \end{aligned}}                                                       \tag{4}
~~~

For the first formula each site lies on at most $`C_{H,r}`$ minimum supports. Indeed the [final strong pair count](a-two-sided-contour-bound-for-integer-relations.md#extracting-large-groups) with $K=r+1$ counts primitive relations. Requiring one given site replaces the at most $n$ locations of the first vertex by at most $r$ locations per shape, taking first the vertex containing that site. In particular $`A_r=O_{H,r}(n)`$. The expected number of intersecting pairs of distinct sampled minimum supports is $`O_{H,r}(n q^{r+1})`$. Delete one site per sampled minimum support for an upper bound on $`L_{<r+1}`$. For a lower bound keep a disjoint family by dropping at most one support per intersecting pair. Now use (3) on the remaining cost with $K=r+1$.

For the second formula, choose this disjoint family of minimum supports in $I$, of size $N$. Each of these supports alone gives precisely $2^r-1$ sums by uniqueness of its collision. Thus $`D(I)\ge N\log_2(2^r/(2^r-1))`$. We justify the reverse bound to the stated precision next.

## Representatives for the short moves

For any $K\ge2$ join two binary words on $I$ when their readings agree and they differ on fewer than $K$ sites. Let $`B_{<K}(I)`$ count the connected components of this finite graph and put $`D_{<K}(I)=|I|-\log_2 B_{<K}(I)`$. We claim

~~~math
       0\le \mathbb E[D(I)-D_{\lt K}(I)]
          \le\frac1{\ln2}\ln W_K(q)
          \ll n q (C K^2 q/H)^{K-1},                               \tag{5}
~~~

in the range of (3) at $a=0$. The first inequality holds since each component has one reading.

Take the lexicographically first word in each component. If two such representatives have the same reading, their difference can contain **no** nonempty signed subrelation on fewer than $K$ sites. Indeed, at the first site of the proposed subrelation one representative has a one. Flipping all sites of the subrelation in that representative is an allowed edge to a strictly earlier word, a contradiction. Thus after fixing one representative in a reading, every other representative in that reading gives a distinct vector counted by $`W_K`$ and supported on $I$. The maximum number of representatives with the same reading is bounded by the total number of these signed binary vectors on $I$, including zero. Its logarithm in bits bounds $`D(I)-D_{<K}(I)`$. Take expectations and use Jensen and the inclusion probabilities to prove (5).

With $K=r+1$ the selected $N$ disjoint supports alone give a graph whose component loss in bits is exactly $`N\log_2(2^r/(2^r-1))`$, by the direct product of the local graphs. For the full graph discard from that family every support meeting any omitted minimum support. Each omission meets at most $r$ members of the disjoint family. All surviving supports are isolated factors in the full graph. The remaining nontrivial factors use at most $r+r^2$ sites per omission. Thus if $M$ supports were omitted in the original greedy selection, the difference in component loss between the two graphs is at most $(r+r^2)M$ bits. The expected omissions are $`O_{H,r}(n q^{r+1})`$. This and (5) give the second formula of (4).

## A uniform expansion through every fixed order

For $F=D$ or $L$ use the inclusion-exclusion coefficients on the full list $J$,

~~~math
       c_F(S)=\sum_{T\subseteq S}(-1)^{|S|-|T|}F(T).
~~~

For every fixed $K\ge2$, uniformly in the width and degree as $q\downarrow0$,

~~~math
     \boxed{\displaystyle
        \mathbb E F(I)
            =\sum_{s=1}^{K-1}\pi_s
                  \sum_{\substack{S\subseteq J\\|S|=s}}c_F(S)
                    +O_{H,K}(n q^K) .}                             \tag{6}
~~~

Use $`\pi_s=0`$ for $s>n$. In particular, for independent retention these are the actual Taylor coefficients at zero with a width-uniform remainder after division by $n$. The constants are uniform for $H$ bounded away from zero. We make no claim of a convergent infinite expansion.

To prove (6) replace $F$ by $`F_{<K}`$ by (3) or (5), at the stated error. This changes none of the coefficients shown since on sets of size below $K$ the two functions agree. Make a graph on the sites of $J$ joining any two in a common **primitive** signed binary relation of size below $K$. Its degree is at most $`\Delta_{H,K}`$ by the same fixed-site pair count as for (4). For the short-move graph it suffices to allow only primitive moves. Each other allowed move is a sequence of primitive moves on disjoint parts of its support. For deletions it likewise suffices to hit all primitive relations below the cutoff.

Consequently $`F_{<K}`$ is additive on site sets separated by this graph. For the component loss this follows because the word graph on such a union is a Cartesian product, and for deletions the constraints are independent. The coefficient of a disconnected site set vanishes by inclusion-exclusion. On any $s$-set the coefficient has magnitude at most $s2^s$. There are at most $`n(1+\Delta_{H,K})^{2s-2}`$ connected $s$-sets, by traversing a spanning tree in both directions from a chosen site. In the exact expansion by Möbius inversion for $`F_{<K}`$, summing the terms with $s\ge K$ therefore costs $`O_{H,K}(n q^K)`$ since $`\pi_s\le q^s`$. This proves (6).

In the other direction, a single signed binary relation of size $r$ and exponent span at most $n/2$ gives $`\gg_r n`$ disjoint translates on a consecutive list, by greedy selection since each translate forbids at most $r^2$ shifts. Each fully included translate costs at least $`\log_2(2^r/(2^r-1))`$ bits in the number of subset sums. Hence

~~~math
                   \mathbb E L(I)\ge\mathbb E D(I)\gg_r n\pi_r .
~~~

This last positive estimate also holds directly at a prime multiplier. The [independent cost choice](a-single-power-removes-all-short-signed-relations.md#prescribing-the-support-rate-and-the-cost-independently) explains the remaining problem. Under failure of uniform growth every sufficiently large fixed band permits the simultaneous disappearance of any prescribed finite initial segment of the expansion. Establishing (1) requires control that persists in that regime.
