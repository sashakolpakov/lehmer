# Packing the last power with one fair sign at each earlier site

Let $`x\ne0`$ in a prime field, and let $`Y_n`$ count the distinct binary subset sums of $`1,x,\ldots,x^{n-1}`$. Assign independent uniform signs $`\sigma_0,\ldots,\sigma_{n-1}`$. Let $`R_n`$ be the largest number of pairwise disjoint subsets $`J\subseteq\{0,\ldots,n-2\}`$ for which

~~~math
              \sum_{j\in J}\sigma_jx^j=-\sigma_{n-1}x^{n-1}.
~~~

The signs are assigned once before any subsets are chosen. Write $`H_2(X)`$ for the **Shannon entropy in bits** of the sum $`X`$ with independent fair binary digits. For every integer $`k\ge1`$ put $`C_1=1`$ and $`C_k=4(k-1)`$ for $`k\ge2`$. At every width and every prime,

~~~math
        \log_2Y_n\ \ge\ H_2(X)
        \ge\ \frac{n}{C_k}\Pr(R_n\lt k).                                    \tag{1}
~~~

In particular, a probability bounded below at one fixed $`k`$ would give the required exponential rate at any family of multipliers where it holds. If the rate vanishes, the random packing at the last power tends to infinity in probability. The bound even allows $`k`$ to grow. With $`g=(\ln Y_n)/n`$ one has $`\Pr(R_n\lt k)\le C_k g/\ln2`$. The first-fit packing bound allows free choice of signs in each representation. Equation (1) also controls failure after a fair assignment of the signs. Establishing a positive failure probability uniformly at a fixed $`k`$ on the required primes remains open. [First-fit packing for one prescribed power](../2026-12-13/disjoint-one-sided-representations-of-one-in-a-slow-power-list.md)

## Switches at one fixed word in a prescribed fiber

Let $`F\subseteq\{0,1\}^m`$ be nonempty, let $`U`$ be uniform on $`F`$, and put $`E=m-\log_2|F|`$. For each site $`i`$ a switch is a word of $`F`$ differing from $`U`$ at $`i`$ and agreeing at every site after $`i`$. Its petal consists of its other changed sites, all before $`i`$. Color the sites independently and uniformly in $`b\ge k`$ colors. A color succeeds at $`i`$ if a switch exists with all of its petal in that color. Different colors give disjoint petals. For a fiber of an additive sum of nonzero weights, every petal is nonempty.

Fix a color. Condition first on the coloring, let $`J`$ be its sites, and expose $`U`$ outside $`J`$. Then reveal $`U_J`$ in decreasing site order. The sum of the expected conditional entropies of these bits is $`H_2(U_J\mid U_{J^c})\ge|J|-E`$ because $`H_2(U)=m-E`$. Whenever there is no alternative value for the current bit its conditional entropy is zero. Every conditional entropy is at most one. The expected number of such determined bits is therefore at most $`E`$. At $`i\in J`$ this determination is exactly failure of the color at $`i`$. The existence of a petal in the color uses only the colors of sites other than $`i`$, so it is independent of the color of $`i`$. Averaging the count over the coloring gives

~~~math
     \sum_i\Pr(\text{the fixed color fails at }i)\le bE .
~~~

Summing over the colors bounds the expected total number of failures by $`b^2E`$. A site with fewer than $`k`$ successful colors contributes at least $`b-k+1`$ failures. Take $`b=1`$ for $`k=1`$ and $`b=2k-2`$ otherwise. The expected number of such sites is at most $`C_k E`$. In particular one anchor and one coloring achieve this simultaneously for all but $`C_k E`$ of the sites. For an additive endpoint fiber, on each successful color the switched bits sum to zero with the signs $`\sigma_j=1-2U_j`$. One may retain just a minimal vanishing subsum containing $`i`$ by decomposing the switch into disjoint minimal subsums. Flipping this part still gives a word of the same endpoint fiber.

To get (1) take $`F`$ to be the actual fiber of a fair random endpoint and remove the conditioning on the endpoint. The averaged deficit equals $`H_2(X)`$. The probability that the maximal one-sided packing has size below $`k`$ at site $`i`$ is no greater than the color failure probability just bounded in aggregate. Its distribution there uses only the first $`i+1`$ signs. Translating those powers to the last $`i+1`$ sites rescales all weights by one nonzero field element, and adding the other earlier sites can only enlarge the packing. Thus each failure probability is at least $`\Pr(R_n\lt k)`$, proving (1). The case of general ordered lists gives the sum of the individual failure probabilities in place of $`n\Pr(R_n\lt k)`$.

One can impose additional integer moment constraints on each switch. Refine the endpoint by the readings $`\sum_j j^t U_j`$ for $`0\le t<s`$, interpreting $`j^0=1`$. The proof remains valid for the resulting simultaneous switches. Each extra reading has at most $`1+n^{t+1}`$ values. Let $`R_n^{(s)}`$ require in addition $`\sum_{j\in J}\sigma_j j^t=-\sigma_{n-1}(n-1)^t`$ at every $`t<s`$. Then

~~~math
       \log_2 Y_n\ge \frac{n}{C_k}\Pr(R_n^{(s)}\lt k)
                    -\sum_{t\lt s}\log_2(1+n^{t+1}).
~~~

The full collection of lower moments makes the condition invariant under translating exponents by the binomial theorem. At fixed $`s`$ the cost is $`O_s(\ln n)`$ and at $`s^2\ln n=o(n)`$ it is $`o(n)`$.

## Integral isolation by the literal masks of one fiber

For words $`u,v`$ put $`M(u,v)_j=|u_j-v_j|`$. In any nonempty family $`F`$ with deficit $`E`$, at all but $`4E`$ sites one common anchor $`U`$ has two switches $`V,W`$ with disjoint petals. Even a zero petal gives the following identity. Coordinate by coordinate,

~~~math
                M(U,V)+M(U,W)-M(V,W)=2e_i .                           \tag{2}
~~~

All coefficients are fixed and all three masks come from the prescribed family, without shifts of their positions. The following sharper exceptional count applies if arbitrary integral combinations are allowed. Set $`L=\langle M(u,v):u,v\in F\rangle_{\mathbb Z}`$. Then

~~~math
           |\{i:2e_i\notin L\}|\le 2E.                                \tag{3}
~~~

Write $`A=\mathbb Z^m/L`$ and $`c_i=2e_i\bmod L`$. For a fixed anchor $`a\in F`$ and differences $`y=u-a,z=v-a`$, subtracting the masks on $`y,z,y-z`$ gives $`\sum_i c_i y_i z_i=0`$. This identity also applies on every section fixing any sites, with an anchor from that section.

Start with all sites having $`c_i\ne0`$. In the subgroup they generate choose a nonzero homomorphism to some prime field as an additive group. Such a homomorphism exists for any nonzero finitely generated abelian group. Let $`J`$ be the nonempty set of generator sites on which it is nonzero. On these coordinates the projected differences span a totally isotropic space for the diagonal bilinear form with entries the images of $`c_i`$. The form is nondegenerate, so the dimension is at most $`\lfloor|J|/2\rfloor`$, including in characteristic two. Projection to pivot coordinates bounds the number of binary patterns on $`J`$ by $`2^{|J|/2}`$. Condition on each such pattern. The corresponding $`y_i,z_i`$ vanish on $`J`$, so repeat using the subgroup generated by the remaining nonzero $`c_i`$. The successive sets can be chosen independently of the conditioning values. If $`h`$ sites in total have nonzero $`c_i`$, the number of words is at most $`2^{h/2}2^{m-h}`$. This proves (3). Families obtained by duplicating pairs of coordinates of otherwise unrestricted binary words give equality. [Earlier polynomial ideal of occupied sites after shifts](../2026-12-15/every-odd-modulus-for-the-occupied-positions-of-a-binary-collision.md)

There is a local refinement. In a set of allowed sites $`I`$, define the lattice using only masks of actual word pairs from $`F`$ whose differences are contained in $`I`$ and have weight at most an integer $`s>2E`$. At most $`\lfloor2E\rfloor`$ sites of $`I`$ lack $`2e_i`$ in this lattice, for every choice of $`I`$. Otherwise take $`\lfloor2E\rfloor+1`$ failing sites. Some section on those sites has relative density at least $`2^{-E}`$ by averaging over the other coordinates. Its pairs satisfy both restrictions, but (3) gives at least one isolated site, a contradiction.
