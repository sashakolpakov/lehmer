# Where a random periodic binary word meets the ends of affine paths

Let $S_n$ be the sums of subsets of $1,x,\ldots,x^{n-1}$ in a prime field $\mathbb F_p$. Write $Y_n=|S_n|$ and $h=(\ln Y_n)/n$. Assume $x\ne0$, $x^n\ne1$ and $Y_n<p$. Choose $k\mid n$ and put $m=n/k$. Write $d(b)$ for the binary sum of a $k$-bit block $b$. Pair all $2^k$ binary blocks in any prescribed perfect matching.

Sample an ordinary uniform binary word as $m$ independent uniform blocks $b_0,\ldots,b_{m-1}$. The maps $z\mapsto x^kz+d(b_i)$ in time order have a unique periodic trajectory $z_m=z_0$. Each $z_i$ belongs to $Z=(1-x^n)^{-1}S_n$, since its numerator is the sum for a cyclic rotation of the word. At time $i$ call $u=d(b_i)$ the actual value and $v$ the value of its matched partner. Build the bipartite graph whose left and right vertices are copies of $Z$, with available edges $z\mapsto x^kz+u$ and $z\mapsto x^kz+v$. For $u\ne v$ its components are paths, since before restriction the two labels trace one cycle on $2p$ vertices. The **depth** of the traversed edge is the smaller number of vertices on the two sides after deleting that edge from its path. For $u=v$ give the edge infinite depth. [The fixed-point trace and the two progressions on a component](long-paths-in-the-affine-graph-of-periodic-binary-words.md)

For an integer $R\ge1$, let $N_R$ count the cuts $0\le i<m$ whose traversed edge has depth at most $R$. Put $\kappa_R=\ln\sec(\pi/(2R+2))$. Then

~~~math
      \mathbb E\exp(\kappa_R N_R)\le Y_n,
      \qquad \Pr(\text{depth at cut zero}\le R)
                        \le \frac{k h}{\kappa_R}.                        \tag{1}
~~~

Thus a fixed positive probability of meeting a path end within fixed distance proves a positive ordinary support exponent at bounded block width. The estimate permits arbitrarily many long paths. Every matching uses the same distribution of the original word, including when different binary block labels give the same residue. The exponential moment also bounds the probability that $N_R\ge s$ by $Y_n e^{-\kappa_R s}$.

## Aligned progressions through the actual endpoints

Fix an integer $r\ge1$ and set $\varepsilon=kh/\kappa_{2r}$. With probability at least $1-(2^k-1)\varepsilon$, the actual first block $b=b_0$ and the two actual endpoints of its edge satisfy **all** of the following inclusions at once:

~~~math
      z_1+j(S_k-d(b))\subseteq Z,\qquad
      z_0+jx^{-k}(S_k-d(b))\subseteq Z
                      \qquad(-r\le j\le r,\ j\in\mathbb Z).            \tag{2}
~~~

Indeed, for each nonzero $k$-bit mask, flipping that mask in every block pairs the alphabet. If the depth of the actual edge exceeds $2r$, a segment of the alternating path extends at least $2r$ edges beyond either endpoint on the outward side of that edge. The right vertices of this path advance by $v-u$ up to sign, and the left by $(v-u)/x^k$. This supplies all the required multiples for that partner. Equal values give a zero step. Each of the other blocks appears as partner in exactly one flip matching. Sum the failure bounds in (1). In the ordinary sumset the prescribed scale of every step in (2) is multiplied by $1-x^n$.

One can also keep almost the entire block alphabet without the factor $2^k$ in the error, with this change of quantifiers. There is a set of at least $(1-\sqrt{2\varepsilon})2^k$ blocks such that for **every ordered pair** $b,b'$ from that set, conditional on $b_0=b$, the two progressions for $v-u=d(b')-d(b)$ occur with probability at least $1-\sqrt{2\varepsilon}$. Thus this second estimate continues to give information for $k\to\infty$ whenever $kr^2h\to0$.

To see this, let $q(b,b')$ be the conditional probability of depth at most $2r$ for this particular pair with $b_0=b$. It does not depend on how other labels are paired. Give the unordered pair weight $(q(b,b')+q(b',b))/2$. For every perfect matching the mean of its edge weights is at most $\varepsilon$ by (1). Any matching consisting of edges of weight greater than $\delta$ extends to a perfect matching, so its endpoints occupy at most a fraction $\varepsilon/\delta$ of the alphabet. The endpoints of a maximal such matching cover every edge of weight greater than $\delta$. On the remaining labels both directed probabilities are at most $2\delta$. Take $\delta=\sqrt{\varepsilon/2}$. A label paired with itself has zero step.

## The exact weight on the first and last edges of a path

Put $\theta=\pi/(2R+2)$. Give the first and last $R$ edges of each path weight $1/(2\cos\theta)$, counting overlap just once. Give its other edges weight $1/2$. The weighted adjacency on the full path has operator norm at most one, as does its left-to-right block. For a path of $\ell\le2R+1$ vertices every edge has the larger weight and the norm is $\cos(\pi/(\ell+1))/\cos\theta\le1$. At $\ell=2R+1$ equality holds, proving optimality of this common multiplier for unrestricted paths.

For $\ell>2R+1$ take the positive vector on the path which is $\sin(i\theta)$ at distance $i-1\le R$ from the left end, equals its reflection at the right end, and is one in between. At the last site of the left sine segment one has $\sin((R+1)\theta)=1$ and $\sin(R\theta)=\cos\theta$. Thus the weighted adjacency fixes this vector there, as well as on its reflection. The sine addition formula gives the same identity in the end segments, and constant values give it in the middle. The positive eigenvector makes the spectral radius one. This proves the norm bound on every component. When the two block values coincide, give the two parallel labels weight $1/2$ each. Their sum is a partial permutation matrix and again has norm at most one.

Condition now on the unordered matched pair at every cut. The $m$ remaining binary choices are independent and fair. Let $W_i$ be the weighted left-to-right matrix for the pair at cut $i$. Every choice sequence has exactly one periodic trajectory, all of whose vertices lie in $Z$. Expanding the trace of $W_0\cdots W_{m-1}$ therefore gives the conditional mean of $\exp(\kappa_R N_R)$: the product of the ordinary weights $1/2$ is the conditional word probability, and each boundary-near edge contributes the extra factor $e^{\kappa_R}$. The trace is at most $Y_n$ because the product has operator norm at most one. Averaging over the pair schedule gives the first inequality in (1). Jensen's inequality and cyclic symmetry of the uniform word give the second.

The open issue is whether a positive proportion of transitions must approach a path end for some bounded block width, pairing and depth, or whether another obstruction excludes the simultaneous configurations (2).
