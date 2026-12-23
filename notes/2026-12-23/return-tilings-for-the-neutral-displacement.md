# Return tilings for the neutral displacement

A positive volume of good prefixes at arbitrarily large lengths suffices to build tilings that return to the same open set with arbitrarily small mean error per digit. All the tilings have finite second moment of the length. We allow the neutral rotation at the start of a prefix to vary.

## The return tiling lemma

Let $T$ act on a finite product of real lines and complex planes by a contracting similarity on each block, with positive contraction factors. Write $`\rho=\|T\|<1`$ and $`\Delta=|\det T|`$. Let $R$ be an orthogonal map on a second real Euclidean space, and let $G$ be the closure of its nonnegative powers. Use a finite alphabet $\mathcal D$ with vectors $`d_-,d_0`$ in the two spaces for each digit $d$. Suppose $E$ is compact with

~~~math
                     E=\bigcup_{d\in\mathcal D}(d_-+TE).
~~~

Let $W$ be a product of open intervals and disks centered at the coordinates of a point $`e_-`$, with positive radii and closure in the interior of $E$. Write $`|U|`$ for Lebesgue volume in the first space. For a word $a$ of length $n$ put

~~~math
   P_a=\sum_{i=0}^{n-1}T^i(a_i)_-,\qquad
   \phi_a(x)=P_a+T^n x,\qquad
   D_a=\sum_{i=0}^{n-1}R^i(a_i)_0.
~~~

Thus $`\phi_{ab}=\phi_a\circ\phi_b`$ and $`D_{ab}=D_a+R^nD_b`$. Call a vector $w$ **visible** if for every $\eta>0$,

~~~math
         \limsup_{n\to\infty}
          \left|\bigcup_{\substack{|a|=n\\\|D_a/n-w\|<\eta}}
                                  \phi_a E\right|>0 .               \tag{1}
~~~

A return tiling is a finite or countable collection $\mathcal C$ of nonempty words such that the patches $`\phi_a W`$, $a\in\mathcal C$, are pairwise disjoint subsets of $W$ and cover it up to a null set. Use probability $`\Delta^{|a|}`$ on these words, as given by a uniform point of $W$. Conditional on any one patch the inverse map $`\phi_a^{-1}`$ returns the point to the uniform law on $W$.

**Lemma.** If $w$ is visible, then for every $\epsilon>0$ there is a finite list of return tilings such that for every $g\in G$ one can choose a tiling from the list satisfying

~~~math
      \boxed{\displaystyle
         \mathbb E_{\mathcal C}\|gD_a-|a|w\|
                      \le\epsilon\,\mathbb E_{\mathcal C}|a|.}       \tag{2}
~~~

Every tiling in the list has $`\mathbb E_{\mathcal C}|a|^2<\infty`$. A choice can be made measurably by using the first qualifying tiling in a fixed ordering.

## A starting tiling

For any bounded range of radii $t\ge0$, the $t$-neighborhood of $\partial W$ has volume $`O_W(t)`$, with a constant also depending on the range. Indeed the neighborhood lies between the products obtained by increasing or decreasing all radii by $t$, using the empty inner set if necessary. We will apply this estimate after undoing the affine map of an individual patch.

Process all words by increasing positive length, breaking ties in any fixed order. Keep $`\phi_a W`$ if it lies in $W$ and is disjoint from every previously kept patch. Let $`p_i`$ be the fraction of $W$ covered at length $i$, and $`e_n=1-\sum_{i=1}^n p_i`$. For a constant $A$ independent of $n$,

~~~math
                  e_n\le A\rho^n+A\sum_{i=1}^n\rho^{n-i}p_i.         \tag{3}
~~~

In fact an uncovered $x\in W$ lies in $`\phi_a E`$ for some word of length $n$. If $`\phi_a W`$ extends outside $W$, the point $x$ is within $O(\rho^n)$ of $\partial W$. Otherwise $`\phi_a W`$ meets a kept patch $`\phi_b W`$ of some length $i\le n$, possibly itself. Taking a point of intersection, we see that

~~~math
          \phi_b^{-1}(x)\in (W+T^{n-i}(E-W))\setminus W .
~~~

This is in a shell of thickness $O(\rho^{n-i})$ about $\partial W$. Its volume back in the original coordinates is $O(\Delta^i\rho^{n-i})$. Summing over kept patches proves (3).

Take $u>1$ sufficiently close to one that $`u\rho<1`$ and $`A(u-1)/(1-u\rho)<1/2`$. For $`F_N=\sum_{n=0}^N u^n e_n`$ we have

~~~math
 \begin{aligned}
       F_N &\le 1+\frac{A}{1-u\rho}
                           \left(1+\sum_{i=1}^N u^i p_i\right),
       \\ \sum_{i=1}^N u^i p_i
           &=1+(u-1)F_N-u^{N+1}e_N.
 \end{aligned}
~~~

Hence $`F_N`$ stays bounded. This gives a return tiling with an exponential tail.

## Good patches in every starting phase

Fix $\eta>0$. There is a number $p>0$ and there are arbitrarily large $n$ such that for **every** $g\in G$ we can find disjoint patches inside $W$ of one common length $`N=n+O_\eta(1)`$ covering a fraction at least $p$ of $W$, with

~~~math
                        \|gD_a-Nw\|\le\eta N                         \tag{4}
~~~

on each of their words. The constants here can also depend on the fixed system and $w$.

Indeed use (1) with tolerance $\eta/3$ and choose the lengths $n$ where the union there has volume bounded below by a fixed positive constant. Among its words choose a maximal disjoint collection of patches $`\phi_a W`$. The union in (1) is covered by the sets $`P_a+T^n(W-W+E)`$ for the selected words, by intersection with a selected patch. Thus the selected patches have total volume bounded below independently of $n$.

For each sufficiently large $t$ there is a word $b$ of length $t$ with $`\phi_b E\subset W`$, by taking a cylinder containing $`e_-`$ and using the diameter bound. The powers $R^t$ with such $t$ are dense in the compact group $G$. Indeed positive powers return arbitrarily close to the identity by compactness, so the closure contains the inverse powers and is unchanged by dropping any finite prefix. A finite choice of these lengths suffices to obtain $`\|gR^t w-w\|\le\eta/3`$ for every $g$, choosing $t$ according to $g$. Prepend the corresponding word $b$ to all the selected words. This multiplies their volume by $\Delta^t$, bounded below uniformly over these choices. The cost $`\|gD_b-tw\|`$ is bounded and (4) follows for large $n$. In particular $p$ depends on the tolerance and the system but is independent of the starting phase and of any earlier return tiling.

## Replacing part of a tiling

Let $B$ be the worst error ratio of a fixed finite list of return tilings of finite second moment,

~~~math
        B=\sup_{g\in G}\min_{\mathcal C}
              \frac{\mathbb E_{\mathcal C}\|gD_a-|a|w\|}
                   {\mathbb E_{\mathcal C}|a|}.
~~~

At each starting phase use a minimizing tiling, breaking ties by the list order. For the rest of this section fix $g$ and the good patches of length $N$ from (4), with union $U$. Use normalized Lebesgue measure on $W$ throughout and write $`p_g=|U|/|W|\ge p`$.

Parse a uniform point by successive returns of the old list, with phase $gR^s$ after $s$ digits. Conditional on the words so far the next branch has its stated law, since the inverse maps return the uniform law. The branch lengths $`L_i`$ have conditional second moments bounded by a constant $C$ from the finite list. Write $`s_i=\sum_{j=1}^i L_j`$, $`s_0=0`$, and stop at $`K=\min\{i:s_i\ge N\}\le N`$. The length satisfies

~~~math
        \mathbb E[(s_K-N)^2]\le\mathbb E\max_{i\le N}L_i^2\le CN.       \tag{5}
~~~

For the word $`a_i`$ of branch $i$ set

~~~math
           Y_i=\|gR^{s_{i-1}}D_{a_i}-L_iw\|-B L_i .
~~~

Its conditional mean given the past is nonpositive and its conditional second moment is bounded by a constant since $`\|D_a\|\le |a|\max_d\|d_0\|`$. Let $`M_K`$ be the sum through $K$ of the $`Y_i`$ minus their respective conditional means. Then $`\mathbb E |M_K|^2=O(N)`$ by orthogonality of the centered increments multiplied by the indicators of $K\ge i$, which are determined before branch $i$. For the concatenated word $a$ through $K$ we therefore have

~~~math
     \|gD_a-s_K w\|\le B s_K+M_K,\qquad
     \mathbb E\big[\mathbf1_{W\setminus U}\|gD_a-s_Kw\|\big]
                \le B\,\mathbb E[\mathbf1_{W\setminus U}s_K]+O(\sqrt N).
                                                                         \tag{6}
~~~

The second bound uses the unconditional absolute first moment of the martingale. It does not require the event $W\setminus U$ to be determined before the stopping time.

### Filling the boundary

Keep the new good patches on $U$. On the rest of $W$ use the stopped old patches disjoint from $U$. Discard any stopped patch contained in $U$. Refine each patch meeting both $U$ and its complement by another branch of the old list, repeating the same decision. This procedure refines whole patches, so each refinement still uses the conditional law of an old branch.

After $j\ge0$ further branches, each still undecided patch has length at least $N+j$. In the inverse coordinates of a length-$`N`$ good patch it meets, its diameter is at most $`\rho^j\mathop{\mathrm{diam}} W`$. Since it also meets the complement of that good patch, it lies in a shell of this thickness about the boundary in those coordinates. The total undecided mass is $O(\rho^j)$ by the shell bound, since the sum of the volume factors $\Delta^N$ over the good patches is $`p_g\le1`$.

This proves coverage up to a null set. Let $Z$ be the total number of further digits used in boundary refinements for a uniform point, counted also on any old patches later discarded. The $L^2$ norm of the cost of refinement step $j+1$ is $`O(\sqrt C\,\rho^{j/2})`$ by its conditional second moment on the undecided patches. Hence $`\|Z\|_2=O(1)`$ uniformly in $N$ and $g$. The extra displacement error is at most $`(\max_d\|d_0\|+\|w\|)Z`$.

The resulting words form a return tiling. Write $L'$ and $D'$ for its length and displacement. Equations (4)–(6) and the refinement bounds give

~~~math
 \begin{aligned}
    &\mathbb E[(L')^2]<\infty,\qquad N\le\mathbb E L'\le N+O(\sqrt N),
    \\ &\mathbb E\|gD'-L'w\|
          \le B\,\mathbb E L'-(B-\eta)p_g N+O(\sqrt N).
 \end{aligned}                                                         \tag{7}
~~~

All implicit constants here are uniform over starting phases for the fixed old list and tolerance.

## Taking the infimum

Let $`B_*`$ be the infimum of $B$ over all such finite lists. It is finite by the starting tiling. Suppose $`B_*>0`$. Take $`\eta=B_*/4`$, fix $p$ from (4), and only then choose an old list with $`B\le B_*+p B_*/8`$. By (7) and $`p_g\ge p`$, at a sufficiently large common choice of $n$ every $g$ admits a return tiling with error ratio at most $`B-p B_*/2<B_*`$. For a fixed tiling the ratio is continuous in $g$, even Lipschitz with constant $`\max_d\|d_0\|`$ for the operator norm. Each of these strict improvements therefore holds on a neighborhood of its phase, with ratio still below $`B_*`$. A finite subcover of $G$ provides a finite list with worst ratio below $`B_*`$ by compactness, a contradiction. Thus $`B_*=0`$, proving (2).
